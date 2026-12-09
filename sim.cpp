#include "sim.hpp"
#include "atom.hpp"
#include "byte_reader.hpp"
#include "geometry.hpp"
#include "instr.hpp"
#include "parts.hpp"
#include "puzzle.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <numbers>
#include <stdexcept>
#include <span>
#include <spanstream>
#include <utility>

inline atom sim_state::get_atom(uint8_t pos) {
    uint8_t wrapped = pos >= 200 ? 0 : pos;
    return atom_buf[wrapped];
}

inline uint8_t sim_state::get_curr_instr(uint8_t emitter_id) {
    return instrs[pc * 6 + emitter_id];
}

struct movement {
    uint8_t molecule_begin;
    uint8_t molecule_end;
    uint8_t dir;
    uint8_t instr;
    uint8_t pivot;
};

void sim_state::step() {
    // Add precursors to the board if all cells are free
    for (int i = 0; i < precursor_count; i++) {
        auto& p = precursors[i];
        bool all_unoccupied = true;
        for (int j = precursors_bank.offsets[p.id]; j < precursors_bank.offsets[p.id + 1]; j++) {
            int8_t q = precursors_bank.positions[j * 2], r = precursors_bank.positions[j * 2 + 1];
            uint8_t atom_pos = rotate_pos(q, r, p.rotation);
            if (atom_buf[(uint8_t)(p.position + atom_pos)] != EMPTY_CELL) {
                all_unoccupied = false;
                break;
            }
        }
        if (all_unoccupied) {
            for (int j = precursors_bank.offsets[p.id]; j < precursors_bank.offsets[p.id + 1]; j++) {
                int8_t q = precursors_bank.positions[j * 2], r = precursors_bank.positions[j * 2 + 1];
                uint8_t atom_pos = rotate_pos(q, r, p.rotation);
                atom atom = precursors_bank.atoms[j];
                atom.rotate(p.rotation);
                atom_buf[(uint8_t)(p.position + atom_pos)] = atom;
            }
        }
    }

    std::array<uint16_t, 200> emitter_dir_map_debond{0};
    std::array<uint16_t, 200> emitter_dir_map_bond{0};
    std::array<movement, 6> movements;
    uint8_t movement_count = 0;
    std::array<uint8_t, 127> movement_atom_pos_buf;
    std::array<uint8_t, 5> emitters_by_phase_count{0};
    std::array<uint8_t, 6> emitters_by_phase[5];

    for (auto &emitter: emitters) {
        auto instr = get_curr_instr(emitter.id);
        auto phase = instr_phase[instr];
        emitters_by_phase[phase][emitters_by_phase_count[phase]++] = emitter.id;
    }

    // I'm collecting info from movement related instrs first.
    uint8_t movement_atom_i = 0;
    for (int i = 0; i < emitters_by_phase_count[1]; i++) {
        auto emitter_i = emitters_by_phase[1][i];
        auto emitter = emitters[emitter_i];
        uint8_t emitter_grid_pos = hex_pos_to_emitter_pos[emitter.pos];
        uint8_t offset = dir_to_offset[emitter.dir];
        uint8_t hit_pos = emitter_grid_pos + offset;
        for (; get_atom(hit_pos) == EMPTY_CELL; hit_pos += offset) {}

        if (get_atom(hit_pos) == WALL) {
            continue;
        }

        if (emitter_dir_map_bond[hit_pos] == 0) {
            movements[movement_count].molecule_begin = movement_atom_i;
            constexpr uint8_t opposite_dir[6] = {3, 4, 5, 0, 1, 2};
            uint8_t opposite = opposite_dir[emitter.dir];
            uint8_t curr = movement_atom_i;
            movement_atom_pos_buf[movement_atom_i++] = hit_pos;
            emitter_dir_map_bond[hit_pos] = 0b1000001 << opposite;
            while (curr < movement_atom_i) {
                uint8_t curr_pos = movement_atom_pos_buf[curr];
                atom atom = atom_buf[curr_pos];
                auto bonds = atom.bonds;
                for (int dir = 0; dir < 6; dir++, bonds >>= 2) {
                    auto offset = dir_to_offset[dir];
                    uint8_t neighbor = curr_pos + offset;
                    if ((bonds & 3) > 0 && emitter_dir_map_bond[neighbor] == 0) {
                        movement_atom_pos_buf[movement_atom_i++] = neighbor;
                        emitter_dir_map_bond[neighbor] = 0b1000001 << opposite;
                    }
                }
                curr++;
            }
            movements[movement_count].molecule_end = movement_atom_i;
            movements[movement_count].dir = emitter.dir;
            movements[movement_count].instr = get_curr_instr(emitter.id);
            movements[movement_count].pivot = hit_pos;
            movement_count++;
        }
    }

    int add_H_event_count = 0;
    std::array<uint8_t, 6> deferred_add_H_event;
    for (int i = 0; i < emitters_by_phase_count[0]; i++) {
        auto emitter_i = emitters_by_phase[0][i];
        auto emitter = emitters[emitter_i];
        uint8_t emitter_grid_pos = hex_pos_to_emitter_pos[emitter.pos];
        uint8_t offset = dir_to_offset[emitter.dir];
        uint8_t hit_pos = emitter_grid_pos + offset;
        for (; get_atom(hit_pos) == EMPTY_CELL; hit_pos += offset) {}

        if (get_atom(hit_pos) == WALL) {
            continue;
        }

        const auto sim_add_H = [&](uint8_t pos) {
            constexpr uint8_t opposite_and_mirrored_dir[6] = {2, 1, 0, 5, 4, 3};
            uint8_t opposite = opposite_and_mirrored_dir[emitter.dir];
            emitter_dir_map_debond[pos] |= 0b1000001 << opposite;
            deferred_add_H_event[add_H_event_count++] = pos;
        };

        const auto sim_remove_H = [&](uint8_t pos) {
            if (atom_buf[pos].get_Hs() == 0) {
                return;
            }
            atom_buf[pos].remove_H_unsafe();
            constexpr uint8_t opposite_dir[6] = {3, 4, 5, 0, 1, 2};
            uint8_t opposite = opposite_dir[emitter.dir];
            emitter_dir_map_bond[pos] |= 0b1000001 << opposite;
        };

        switch (get_curr_instr(emitter.id)) {
            case add_h: {
                sim_add_H(hit_pos);
                break;
            }
            case remove_h: {
                sim_remove_H(hit_pos);
                break;
            }
            case shunt_h: {
                if (atom_buf[hit_pos].get_Hs() == 0) {
                    break;
                }
                sim_remove_H(hit_pos);
                uint8_t hit_pos2 = hit_pos + offset;
                for (; get_atom(hit_pos2) == EMPTY_CELL; hit_pos2 += offset) {}
                if (get_atom(hit_pos2) == WALL) {
                    break;
                }
                sim_add_H(hit_pos2);
                break;
            }
            default:
                std::unreachable();
        }
    }

    for (int i = 0; i < add_H_event_count; i++) {
        uint8_t pos = deferred_add_H_event[i];
        if (atom_buf[pos].get_Hs() < max_bonds[atom_buf[pos].get_element()]) {
            atom_buf[pos].add_H_unsafe();
        }
    }

    struct _bond {
        uint8_t pos;
        uint8_t bond_dir; // one of 0, 1, 2
        uint16_t get_positional_priority() { // Optimally 10 bits, here 16 bits for convenience
            uint8_t opposite = ~pos;
            int r = opposite >> 4;
            int q = opposite & 15;
            int is_flat = bond_dir == 0;
            return (uint16_t)(r << 12 | is_flat << 8 | q << 4 | bond_dir);
        }
        _bond opposite() {
            uint8_t offset = dir_to_offset[bond_dir];
            constexpr uint8_t opposite_dir[6] = {3, 4, 5, 0, 1, 2};
            return {(uint8_t)(pos + offset), opposite_dir[bond_dir]};
        }
    };
    // debond
    {
        while (true) {
            // TODO: Scanning the whole board is unnecessary. Do some trimming
            uint32_t best_prio = 0;
            _bond best_bond;
            for (uint8_t pos = 6; pos < 199; pos++) {
                if (atom_buf[pos].energy >= 0) { continue; }
                uint16_t bonds_all = atom_buf[pos].bonds;
                for (uint8_t dir = 0; dir < 6; dir++, bonds_all >>= 2) {
                    int bonds = bonds_all & 3;   // prio 1, 2 bits
                    if (bonds == 0) { continue; }
                    uint8_t offset = dir_to_offset[dir];
                    uint8_t other_pos = pos + offset;
                    uint8_t e_l, e_h;            // prio 2.1 & 2.2, 6 bits total
                    std::tie(e_l, e_h) = std::minmax(atom_buf[pos].get_element(), atom_buf[other_pos].get_element());
                    uint8_t prio_1_2 = bonds << 6 | e_l << 3 | e_h;
                    uint16_t emitters1 = emitter_dir_map_debond[pos] >> (5 - dir);
                    constexpr uint8_t opposite_and_mirrored_dir[6] = {2, 1, 0, 5, 4, 3};
                    uint16_t emitters2 = emitter_dir_map_debond[other_pos] >> opposite_and_mirrored_dir[dir];
                    uint16_t emitters = emitters1 | emitters2;
                    uint8_t prio3 = ~(emitters ^ (emitters - 1)); // prio 3, optimally 6 bits
                    _bond b;
                    if (dir < 3) {
                        b = {pos, dir};
                    } else {
                        b = {other_pos, (uint8_t)(dir - 3)};
                    }
                    uint16_t prio4 = b.get_positional_priority();
                    uint32_t prio = prio_1_2 << 24 | prio3 << 16 | prio4;
                    if (prio > best_prio) {
                        best_prio = prio;
                        best_bond = b;
                    }
                }
            }
            if (best_prio == 0) break;
            atom_buf[best_bond.pos].debond_unsafe(best_bond.bond_dir);
            _bond opposite = best_bond.opposite();
            atom_buf[opposite.pos].debond_unsafe(opposite.bond_dir);
        }
    }

    // move or rotate
    {
        std::array<atom, 200> atom_buf_prev = atom_buf;
        std::array<uint16_t, 200> emitter_dir_map_bond_prev = emitter_dir_map_bond;
        for (int i = 0; i < movement_atom_i; i++) {
            atom_buf[movement_atom_pos_buf[i]] = EMPTY_CELL;
            emitter_dir_map_bond[movement_atom_pos_buf[i]] = 0;
        }
        // Detect Collision
        {
            struct _coord {
                float x;
                float y;

                inline _coord operator+(_coord other) const {
                    return _coord{x + other.x, y + other.y};
                }

                inline _coord operator-(_coord other) const {
                    return _coord{x - other.x, y - other.y};
                }

                inline _coord operator*(float factor) const {
                    return _coord{x * factor, y * factor};
                }
            };

            constexpr auto get_screen_position_by_coords = [](int8_t q, int8_t r) {
                return _coord{q * 34.f + r * 17.f, r * 30.f};
            };

            constexpr auto get_screen_position = [](uint8_t pos) {
                int q = pos % 16;
                int r = pos / 16;
                return _coord{q * 34.f + r * 17.f, r * 30.f};
            };

            constexpr auto rotate_position = [](_coord to_rotate, _coord pivot, float theta) {
                _coord d = to_rotate - pivot;
                _coord rotated = _coord{
                    std::cos(theta) * d.x - std::sin(theta) * d.y,
                    std::sin(theta) * d.x + std::cos(theta) * d.y};
                return rotated + pivot;
            };

            constexpr std::array<_coord, 6> dir_to_position_offset = {
                _coord{34.f, 0.f}, _coord{17.f, 30.f}, _coord{-17.f, 30.f},
                _coord{-34.f, 0.f}, _coord{-17.f, -30.f}, _coord{17.f, -30.f},
            };

            constexpr auto is_near_enough = [](_coord a, _coord b) {
                return (a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y) < 29.f * 29.f;
            };

            // Fun fact: _coord is 8 bytes, somehow making this buffer the largest used by this sim!
            std::array<_coord, 127> pos_buf;
            constexpr int tests_per_cycle = 10;
            for (int t = 1; t < tests_per_cycle; t++) {
                for (int i = 0; i < movement_count; i++) {
                    movement mv = movements[i];
                    const _coord offset = dir_to_position_offset[mv.dir];
                    for (uint8_t j = mv.molecule_begin; j < mv.molecule_end; j++) {
                        uint8_t pos = movement_atom_pos_buf[j];
                        _coord screen_pos = get_screen_position(pos);
                        switch(mv.instr) {
                            case push: screen_pos = screen_pos + offset * ((float)t / tests_per_cycle); break;
                            case pull: screen_pos = screen_pos - offset * ((float)t / tests_per_cycle); break;
                            case rotate_l:
                            case rotate_r: {
                                float theta = (std::numbers::pi / 3 / tests_per_cycle) * t;
                                if (mv.instr == rotate_r) {
                                    theta *= -1.f;
                                }
                                _coord pivot = get_screen_position(mv.pivot);
                                screen_pos = rotate_position(screen_pos, pivot, theta);
                                break;
                            }
                            default:
                                std::unreachable();
                        }
                        pos_buf[j] = screen_pos;
                    }
                }
                // Tests moving molecules against each other in O(n^2)
                for (int i = 0; i < movement_count; i++) {
                    movement mv = movements[i];
                    for (int j = mv.molecule_begin; j < mv.molecule_end; j++) {
                        for (int k = 0; k < mv.molecule_begin; k++) {
                            if (is_near_enough(pos_buf[j], pos_buf[k])) {
                                throw std::runtime_error("Atom-Atom Collision");
                            }
                        }
                    }
                }
                // Test moving molecules against atoms not moving on the board in O(n).
                // I test the four cells that forms the bounding box of the q and r coordinates of the moved atom,
                // though actually an atom can only touch 3 cells at max.
                for (int j = 0; j < movement_atom_i; j++) {
                    _coord pos = pos_buf[j];
                    float rf = pos.y / 30.f;
                    float qf = (pos.x - rf * 17.f) / 34.f;
                    int8_t r = floor(rf);
                    int8_t q = floor(qf);
                    for (int k = 0; k < 4; k++) {
                        int8_t q_test = q + (k >> 1);
                        int8_t r_test = r + (k & 1);
                        uint8_t static_pos = coord_to_offset(q_test, r_test);
                        if (get_atom(static_pos) != EMPTY_CELL && is_near_enough(pos, get_screen_position_by_coords(q_test, r_test))) {
                            if (get_atom(static_pos) == WALL) {
                                throw std::runtime_error("Atom-Wall Collision");
                            } else {
                                throw std::runtime_error("Atom-Atom Collision");
                            }
                        }
                    }
                }
            }
        }
        for (int i = 0; i < movement_count; i++) {
            movement mv = movements[i];
            const uint8_t offset = dir_to_offset[mv.dir];
            for (uint8_t j = mv.molecule_begin; j < mv.molecule_end; j++) {
                uint8_t pos_prev = movement_atom_pos_buf[j];
                atom prev = atom_buf_prev[pos_prev];
                uint8_t pos_after;
                switch(mv.instr) {
                    case push: pos_after = pos_prev + offset; break;
                    case pull: pos_after = pos_prev - offset; break;
                    case rotate_l:
                    case rotate_r:
                        prev.rotate_by_60(mv.instr == rotate_l);
                        pos_after = rotate_pos_by_60(pos_prev, mv.pivot, mv.instr == rotate_l);
                        break;
                    default:
                        std::unreachable();
                }
                if (get_atom(pos_after) != EMPTY_CELL) {
                    throw std::runtime_error("Collision at end of movement (not a full collision detection)");
                }
                atom_buf[pos_after] = prev;
                emitter_dir_map_bond[pos_after] = emitter_dir_map_bond_prev[pos_prev];
            }
        }
    }

    // Bond
    {
        while (true) {
            // TODO: Scanning the whole board is unnecessary. Do some trimming
            uint32_t best_prio = 0xFFFFFFFF;
            _bond best_bond;
            for (uint8_t pos = 6; pos < 199; pos++) {
                if (atom_buf[pos].energy <= 0) { continue; }
                uint16_t bonds_all = atom_buf[pos].bonds;
                // Due to the symmetry I will only iterate half of all directions
                for (uint8_t dir = 0; dir < 3; dir++, bonds_all >>= 2) {
                    int bonds = bonds_all & 3;   // prio 1, 2 bits
                    uint8_t offset = dir_to_offset[dir];
                    uint8_t other_pos = pos + offset;
                    if (bonds == 3 || get_atom(other_pos).energy <= 0) { continue; }
                    uint8_t e_l, e_h;            // prio 2.1 & 2.2, 6 bits total
                    std::tie(e_l, e_h) = std::minmax(atom_buf[pos].get_element(), atom_buf[other_pos].get_element());
                    uint8_t prio_1_2 = bonds << 6 | e_l << 3 | e_h;
                    uint16_t emitters1 = emitter_dir_map_bond[pos] >> (dir + 1);
                    constexpr uint8_t opposite_dir[6] = {3, 4, 5, 0, 1, 2};
                    uint16_t emitters2 = emitter_dir_map_bond[other_pos] >> (opposite_dir[dir] + 1);
                    uint16_t emitters = emitters1 | emitters2;
                    uint8_t prio3 = emitters ^ (emitters - 1); // prio 3, optimally 6 bits
                    _bond b = {pos, dir};
                    uint16_t prio4 = b.get_positional_priority();
                    uint32_t prio = prio_1_2 << 24 | prio3 << 16 | prio4;
                    if (prio < best_prio) {
                        best_prio = prio;
                        best_bond = b;
                    }
                }
            }
            if (best_prio == 0xFFFFFFFF) break;
            atom_buf[best_bond.pos].add_bond_unsafe(best_bond.bond_dir);
            _bond opposite = best_bond.opposite();
            atom_buf[opposite.pos].add_bond_unsafe(opposite.bond_dir);
        }
    }

    // erase or output
    std::array<uint8_t, 200> erase_buf = {0};
    std::array<uint8_t, 127> poss_to_erase;
    uint8_t pos_count_to_erase = 0;
    for (int i = 0; i < emitters_by_phase_count[2]; i++) {
        auto emitter_i = emitters_by_phase[2][i];
        auto emitter = emitters[emitter_i];
        uint8_t emitter_grid_pos = hex_pos_to_emitter_pos[emitter.pos];
        uint8_t offset = dir_to_offset[emitter.dir];
        uint8_t hit_pos = emitter_grid_pos + offset;
        for (; get_atom(hit_pos) == EMPTY_CELL; hit_pos += offset) {}

        if (erase_buf[hit_pos]) {
            continue;
        }

        if (get_atom(hit_pos) == WALL) {
            continue;
        }
        uint8_t min_pos = hit_pos;
        uint8_t curr = pos_count_to_erase;
        poss_to_erase[pos_count_to_erase++] = hit_pos;
        erase_buf[hit_pos] = 1;
        while (curr < pos_count_to_erase) {
            uint8_t curr_pos = poss_to_erase[curr];
            atom atom = atom_buf[curr_pos];
            auto bonds = atom.bonds;
            for (int dir = 0; dir < 6; dir++, bonds >>= 2) {
                auto offset = dir_to_offset[dir];
                uint8_t neighbor = curr_pos + offset;
                if ((bonds & 3) > 0 && erase_buf[neighbor] == 0) {
                    min_pos = std::min(neighbor, min_pos);
                    poss_to_erase[pos_count_to_erase++] = neighbor;
                    erase_buf[neighbor] = 1;
                }
            }
            curr++;
        }

        if (get_curr_instr(emitter_i) == output) {
            outputs++;
            uint16_t target_begin = puzzles[puzzle_id].target_begin;
            uint8_t variants = puzzles[puzzle_id].target_variants;
            uint8_t target_atoms = puzzles[puzzle_id].atoms;
            bool matches_any = false;
            for (int v = 0; v < variants; v++) {
                bool matches = true;
                for (int a = 0; a < target_atoms; a++) {
                    int atom_i = target_begin + v * target_atoms + a;
                    uint8_t pos = puzzle_target_pos_buf[atom_i] + min_pos;
                    if (puzzle_target_buf[atom_i] != get_atom(pos)) { // It is possible that the offsetted position lies out of the board
                        matches = false;
                        break;
                    }
                }
                if (matches) {
                    matches_any = true;
                    break;
                }
            }
            if (!matches_any) {
                throw std::runtime_error("Incorrect Product");
            }
        }
    }
    for (int i = 0; i < pos_count_to_erase; i++) {
        atom_buf[poss_to_erase[i]] = EMPTY_CELL;
    }

    // slide emitters
    for (int i = 0; i < emitters_by_phase_count[3]; i++) {
        auto emitter_i = emitters_by_phase[3][i];
        auto &emitter = emitters[emitter_i];
        if (instrs[pc * 6 + emitter_i] == instr::slide_r) {
            if (emitter.pos < 41) {
                emitter.pos++;
            } else {
                emitter.pos = 0;
            }
        } else {
            if (emitter.pos > 0) {
                emitter.pos--;
            } else {
                emitter.pos = 41;
            }
        }
    }

    pc++;
    if (pc >= instr_len) pc = 0;
    cycles++;
}

void sim_state::simulate(uint64_t timeout) {
    while (true) {
        step();
        if (get_output_count() >= 120) {
            return;
        }
        if (get_cycles() >= timeout) {
            return;
        }
    }
}

sim_state sim_state::from_solution_file(const char* path) {
    if (strcmp(path, "-") == 0) {
        return from_istream(std::cin);
    } else {
        std::ifstream file_stream{path, std::ios::binary};
        return from_istream(file_stream);
    }
}

sim_state sim_state::from_data(const char* data, size_t length) {
    std::ispanstream input{std::span(data, length)};
    return from_istream(input);
}

sim_state sim_state::from_istream(std::istream& input) {
    byte_reader reader{input};

    std::array<uint8_t, 6 * 24> _instrs;
    uint8_t _instr_len = 0;
    uint8_t _precursor_count = 0;
    std::array<precursor_part, 127> _precursors;
    std::array<emitter_part, 6> _emitters;
    uint8_t _emitter_part_count = 0;
    uint8_t _metric_instrs = 0;

    int32_t version = reader.read_int32_le();
    if (version < 1003) {
        throw std::runtime_error("Unsupported version");
    }
    int32_t _puzzle_id = reader.read_int32_le();
    if (_puzzle_id < 0 || _puzzle_id >= 80 || puzzles[_puzzle_id].available_precursors == 0) {
        throw std::runtime_error("Invalid Puzzle ID");
    }
    reader.skip_string();
    int32_t metric_count = reader.read_int32_le();
    int32_t _metrics[3] = {-1, -1, -1};
    for (int i = 0; i < metric_count; i++) {
        int32_t metric_type = reader.read_int32_le();
        int32_t val = reader.read_int32_le();
        if (metric_type >= 0 && metric_type < 3) {
            _metrics[metric_type] = val;
        }
    }
    int32_t part_count = reader.read_int32_le();
    int emitters_appeared = 0;
    for (int i = 0; i < part_count; i++) {
        int32_t part_type = reader.read_int32_le();
        int32_t q = reader.read_int32_le();
        int32_t r = reader.read_int32_le();
        uint8_t pos = coord_to_offset(q + 6, r + 6);
        uint8_t dir = (reader.read_int32_le() % 6 + 6) % 6;
        if (reader.read_bool()) {
            int32_t precursor_id = reader.read_int32_le();
            reader.read_int32_le();
            reader.skip_string();
            precursor_id--;
            if (precursor_id < 0 || precursor_id >= 23) {
                throw std::runtime_error("Invalid Precursor ID");
            }
            if ((puzzles[_puzzle_id].available_precursors & (1 << precursor_id)) == 0) {
                throw std::runtime_error("Precursor not allowed by this puzzle");
            }
            _precursors[_precursor_count++] = {(uint8_t)precursor_id, dir, pos};
            // TODO: Check overlapping, bounds check
        } else {
            int32_t emitter_id = reader.read_int32_le();
            if (emitter_id < 0 || emitter_id >= 6) {
                throw std::runtime_error("Emitter ID must be an integer in [0, 5]");
            }
            if (emitters_appeared & (1 << emitter_id)) {
                throw std::runtime_error("Emitter ID duplicated. This solution cannot be created in the game.");
            }
            emitters_appeared |= (1 << emitter_id);

            uint8_t emitter_pos;
            for (emitter_pos = 0; emitter_pos < 42; emitter_pos++) {
                if (hex_pos_to_emitter_pos[emitter_pos] == pos) {
                    break;
                }
            }
            if (emitter_pos == 42) {
                throw std::runtime_error("Emitter not on the outer ring of the board. This solution cannot be created in the game.");
            }

            int32_t instrs = reader.read_int32_le();
            if (instrs > 24) {
                throw std::runtime_error("Too many instructions on an emitter. This solution cannot be created in the game.");
            }
            uint8_t last_instr = 0;
            for (int j = 0; j < instrs; j++) {
                uint8_t instr = reader.read_byte();
                if (instr > 11) {
                    throw std::runtime_error("Invalid instruction");
                }
                _instrs[6 * j + emitter_id] = instr;
                if (instr != 0) {
                    last_instr = j + 1;
                    _metric_instrs++;
                }
            }
            _emitters[emitter_id] = {(uint8_t)emitter_id, dir, emitter_pos};
            if (last_instr > 0) {
                _emitter_part_count++;
            }
            _instr_len = std::max(_instr_len, last_instr);
        }
    }
    return sim_state{_instrs, _instr_len, (uint8_t)_puzzle_id, _precursor_count,
        (uint8_t)(_precursor_count + _emitter_part_count), _metric_instrs, _precursors, _emitters};
}
