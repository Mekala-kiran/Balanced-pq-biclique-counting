# Balanced-pq-biclique-counting

# Input Format
Each input graph is stored as a text file containing one edge per line:
u v sign

where:
* `u` is a vertex in partition (U)
* `v` is a vertex in partition (V)
* `sign = 1` denotes a positive edge
* `sign = 0` denotes a negative edge

Example


1 10 1
1 15 0
2 10 1

# SBCList++ Program

# Compilation

g++ -O2 -mcmodel=medium -o bclist_program bclist_new.cpp \
-lboost_system -lboost_filesystem


 # Execution
./bclist_program senate.txt p q 1

where:

* `senate.txt` is the input graph
* `p` and `q` denote the biclique size constraints
* `1` enables balanced biclique enumeration

# BBWC Program

## Compilation

g++ BBWC.cpp -O3 -o bbwc


## Execution
./bbwc senate.txt

where:
* `senate.txt` is the input signed bipartite graph

# BBVP Program

## Compilation


g++ BBVP.cpp -O3 -o bbvp


## Execution

./bbvp senate.txt p q


where:

* `senate.txt` is the input graph
* `p` and `q` denote the biclique size constraints

# Output

Each program reports the total number of balanced structures discovered along with the execution time and memory usage.

