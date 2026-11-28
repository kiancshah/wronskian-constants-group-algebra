# Wronskian constants c(p): three evaluations in the permutation group algebra

Code for the timings in

> K. C. Shah and A. V. Kiselev, *New integer sequence OEIS A392714 counts Wronskians, II. Computing within the permutation group algebra* (submitted to SciPost Physics Proceedings, Group36, Valladolid 2026).

The alternated composition of N = 2p differential operators of strict order p on the line equals c(p) times the Wronskian of their coefficients times d^p/dx^p. The integers c(p) form the sequence [OEIS A392714](https://oeis.org/A392714): 1, 2, 90, 586656, 1915103977500, ...

Both programs evaluate

    c(p) * 0! 1! ... (N-1)!  =  sum over sigma in Phi_p of  (-1)^sigma * prod_{k=1}^{N-1} E_k(sigma)^(falling p)

in three ways:

| name in the paper | `bench.py` | `bench.cpp` | what it does |
|---|---|---|---|
| Generator ver. 1 | `ver1` | `A` | all N! permutations, discard sigma(1) != 1, test T_k >= 0, closed form for the survivors |
| Generator ver. 2 | `ver2` | `B` | backtracking with pruning, closed form evaluated from scratch for every leaf |
| Algorithm 1 | `dev` | `C` | backtracking with the deviation vector carried along the branch, falling factorials from a table |

`bench.cpp` has two further variants that are not in the paper: `D` (Algorithm 1 with the partial products carried down the tree) and `E` (ver. 2 with E_k carried along the branch and the same table).

## Run

Python 3.8 or later, no dependencies:

    python3 bench.py dev 5
    # prints: variant, p, seconds, |Phi_p|, c(p)

C++ (GCC or Clang, needs `unsigned __int128`; 576-bit integers, enough for p <= 7):

    g++ -O2 -o bench bench.cpp
    ./bench 5 C
    # prints: variant, p, seconds, |Phi_p|, e_p - o_p, sign, and c(p) * 0! 1! ... (N-1)! in hexadecimal

## Check

    python3 bench.py dev 4      # ... 1001 586656
    python3 bench.py dev 5      # ... 53109 1915103977500

The benchmark code was written with the AI system Claude and checked against the known values of c(p) for p <= 7.
