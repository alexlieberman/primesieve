libprimesieve examples
======================

This directory contains C/C++ example programs that show how to
generate primes using libprimesieve.

Build instructions
==================

Run the commands below from the root primesieve directory.

```sh
cmake -DBUILD_EXAMPLES=ON .
cmake --build . --parallel
```

Experimental one-way mod-6 sieve
=================================

`one_way_mod6` is a single-threaded comparison executable. It keeps two
packed candidate arrays for `6k - 1` and `6k + 1`. The lower path is
sieved using lower-path primes only. Those primes also mark the upper
path, which then marks its own composites. Small-prime hits use
repeating word masks.

Build it with the examples, then run these commands from the root directory:

```sh
cmake -S . -B build -DBUILD_EXAMPLES=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
./build/examples/cpp/one_way_mod6 1000000
./build/examples/cpp/one_way_mod6 1000000 primes
./build/examples/cpp/one_way_mod6 1000000 twins
./build/examples/cpp/one_way_mod6 1000000000 --benchmark
./build/primesieve 1000000000 -t1 -c12 -q --time
```

The limit is inclusive and capped at one billion. Both primes in a twin
pair must be within the limit. The one-way executable keeps its full
working arrays in memory, using roughly 40 MiB for the two arrays at
the maximum limit. The regular `primesieve` executable provides the
segmented comparison.
