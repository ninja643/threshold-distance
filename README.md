# Threshold Distance of Graphs

Reference and optimized implementations accompanying the manuscript
*Threshold Distance of Graphs: Bounds and Computation*.

The programs compute the squared Euclidean threshold distance using the
exact formula from the manuscript. They enumerate distinct tree degree
sequences, not individual trees or isomorphism classes. For each requested
order, they report the maximum squared distance, the number of examined
sequences, and all maximizing degree sequences.

## Implementations

- `threshold_distance.py`: readable Python reference implementation.
  The distance is evaluated in linear time using adjusted degrees, prefix
  sums and two pointers.
- `threshold_distance.cpp`: optimized C++17 implementation. The recursive
  search incrementally maintains the first Zagreb index and positive pair
  sums for the non-leaf entries. Contributions involving leaves are
  calculated using arithmetic progressions. One traversal covers all
  requested orders up to the specified maximum.

Both implementations use exact integer arithmetic within the supported
numerical range; the C++ version uses 64-bit integers for distances and
sequence counts. No third-party libraries are required.

## Prerequisites

For Docker-based execution, install Docker with Docker Compose:

https://docs.docker.com/compose/install/

Docker Desktop includes Docker Compose and is available for Windows,
macOS and Linux. On a Linux server, Docker Engine and the Compose plugin
may be used instead.

Verify the installation:

```bash
docker --version
docker compose version
```

No local Python installation or C++ compiler is required when using Docker.

## Running with Docker

Clone the repository and open its directory:

```bash
git clone https://github.com/ninja643/threshold-distance.git
cd threshold-distance
```

Both services default to unrestricted trees of orders 6 through 34.

### Python reference implementation

```bash
docker compose run --rm search-python
```

Chemical trees of orders 6 through 140:

```bash
docker compose run --rm search-python --min-order 6 --max-order 140 --max-degree 4
```

### Optimized C++ implementation

Unrestricted trees of orders 2 through 84:

```bash
docker compose run --rm search-cpp --min-order 2 --max-order 84
```

Chemical trees of orders 6 through 140:

```bash
docker compose run --rm search-cpp --min-order 6 --max-order 140 --max-degree 4
```

The C++ service compiles the program using GCC with the `-O3` optimization
flag and executes it in the container. Source files are mounted read-only;
temporary build files remain in the container.

## Command-line arguments

| Argument | Meaning | Default |
|---|---|---|
| `--min-order N` | Smallest tree order (inclusive) | 6 |
| `--max-order N` | Largest tree order (inclusive) | 34 |
| `--max-degree D` | Optional upper bound on the maximum vertex degree | Unrestricted |

Tree orders must be at least two. The minimum order cannot exceed the
maximum order. The maximum-degree bound must be at least two if any
requested order is greater than two.

To search a single order, use the same minimum and maximum order.

## Running without Docker

Python 3.10 or newer:

```bash
python threshold_distance.py --min-order 6 --max-order 34
```

A C++17-compatible compiler, for example GCC:

```bash
g++ -std=c++17 -O3 threshold_distance.cpp -o threshold_distance
./threshold_distance --min-order 2 --max-order 84
```

Both programs accept the same command-line arguments.

## Reproducing the results

Representative results for unrestricted trees:

| Order | Degree sequences examined | Maximum squared distance | Maximizing degree sequences |
|---:|---:|---:|---:|
| 6 | 5 | 4 | 2 |
| 34 | 8,349 | 118 | 1 |
| 59 | 614,154 | 244 | 1 |
| 60 | 715,220 | 248 | 2 |
| 84 | 20,506,255 | 392 | 1 |

The full unrestricted search over orders 2 through 84 examines
161,734,221 degree sequences. The chemical-tree search over orders 6
through 140 examines 78,677 degree sequences.

The exhaustive search outputs of the Python and C++ implementations were
cross-checked for unrestricted trees of orders 2 through 34 and chemical
trees of orders 6 through 140. The outputs agreed, including the maximum
values, maximizing sequences and sequence counts.

The Python implementation is intended primarily for readability and
independent verification. Use the optimized C++ implementation for large
unrestricted searches. Execution times depend on the hardware, compiler
and execution environment.

## License

The software is distributed under the MIT License. See [LICENSE](LICENSE).
