### TODO
- Validate precursors when loading solution (available in puzzle, overlap, out of bounds)
- A lot of other stuff

### Building
Build the main program with `make`, or build the stepping debugger with `make molek-traz`.
Build the C shared library with `make libmoleksimlatz.so`, or build all three with `make all`.
Use `make clean` to remove the generated binaries and library.

Build directly with gcc:
```sh
g++ main.cpp sim.cpp -O2 -s -std=c++23 -o molek-simlatz
```

Use this for a stepping debugger, which prints all atoms to the console every cycle (cannot print bonds, I wish to know how to)

```sh
g++ main_trace.cpp sim.cpp -O2 -s -std=c++23 -o molek-traz
```

You can try with any POSIX-compliant compiler and any flags you like.

### Usage
```sh
molek-simlatz [OPTIONS] FILE...
```

Each file is simulated in order. Processing continues after a file fails, and
the program exits with a nonzero status if any file fails.

Options:
- `-h, --help`: Show help and exit
- `-q, --quiet`: Reduce status output
- `-T --timeout`: Set the simulation timeout (default 100000)
