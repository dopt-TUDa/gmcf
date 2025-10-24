# GMCF

GMCF is a column generation framework for **G**eneralized **M**in-**C**ost **F**low Problems. It is based on the branch-and-cut solver [SCIP](https://scipopt.org/) and solves instances given in DIMACS format with an added column for arc efficiencies. Without any settings, the generic path formulation of the problem is solved. The pricing problem is solved using dynamic programming.

## Usage

To run GMCF, a SCIP installation is needed. Set the shell variable `$SCIP_PATH` to point to the SCIP main directory. Compile SCIP and GMCF by using the Makefile (cmake does not work): `make OPT=opt` or `make OPT=dbg` to compile in optimized or debug mode. Run a single instance with `bin/gmcf <file.dimacs>` to solve an instance saved in `<file.dimacs>`.

Possible command line options:

- `-s settings/<settingsfile.set>` to read settings parameters.
- `-t <time>` to set a specific timelimit.
- `-v <verblevel>` to set a specific verblevel.
- `-l <file.sol>` to start with an initial solution stored in solution file.
- `-m <memory>` to set a specific memorylimit.
- `-c <cutoff>` to set a specific objective cutoffbound.

Run `make OPT=opt TEST=<testset> SETTINGS=<settingsfile> test` to run a whole testset using custom settings. For this, `check/testsets/testset.test` needs to contain the paths to each instance and `check/testsets/testset.solu` can contain solution values. An example is given with the `short` testset.

## Repository Structure

- **check**: testsets, evaluation of (cluster) results
- **doc**: html and css for creation of documentation. Run `make doc` to create documentation.
- **graphs**: small test instances.
- **settings**: some settings files.
- **src**: source folder.

## DIMACS format

Line starts with special symbol to define line usage (node indices range from 1 to n)

- c: comment lines (ignored)
- p: problem definition, line should start with `p min n m` with `n` as number of nodes and `m` as number of arcs
- n: node description, followed by index and supply of node (`n idx suppy`)
- a: arc desription, followed by source, target, lowerbound, upperbound, cost, efficiency (`a src tgt lb ub cost eff`)

Every line is ended with an newline character (do not forget the last line).

An example file looks like:

```txt
c small example
c this could be your comment!
c
c opt: 7.5
c vars (1,2) = 1
c      (1,3) = 1
c      (3,5) = 1
c      (2,4) = 1
c      (4,5) = 0.5
c
p min 5 7
n 1 3
n 5 -1
a 1 2 0 1 1 1
a 1 3 0 1 3 1
a 2 3 0 1 1 0.3
a 2 4 0 1 1 0.5
a 4 3 0 1 2 1
a 3 5 0 1 1 0.5
a 4 5 0 1 3 1
```

## Generalized Min-Cost Flows

The formulation of the **generalized min-cost flow problem** problem we use is given by:

$$\begin{equation}\tag{GMCF}
\begin{aligned}
    \min_{x}\quad &\sum_{a \in A} c_a\, x_a, &&\\
    \text{s.t.}\quad &\sum_{a \in \delta^+(v)} x_a - \sum_{a \in \delta^-(v)} \mu_a x_a = b_v &&\quad\forall v \in V,\; b_v \leq 0, \\
    &\sum_{a \in \delta^+(v)} x_a - \sum_{a \in \delta^-(v)} \mu_a x_a \leq b_v &&\quad\forall v \in V,\; b_v > 0, \\
    &0 \leq x_a \leq u_a &&\quad\forall a \in A.
\end{aligned}
\end{equation}$$

By setting `gmcf/edgeformulation = true` we can solve this problem with an LP solver of our choice. By additionally activating `gmcf/super_nodes = true` we can create additional nodes $s$ and $t$ (and corresponding arcs) and solve the formulation:

$$\begin{equation}\tag{GMCF-A}
\begin{aligned}
    \min_{x} \quad &\sum_{a \in A} c_a \, x_a, && \\
    &\sum_{a \in \delta^+(v)} x_a - \sum_{a \in \delta^-(v)} \mu_a x_a = 0 &&\forall v \in V\setminus\{s, t\}, \\
    &\sum_{a \in \delta^+(v)} x_a - \sum_{a \in \delta^-(v)} \mu_a x_a = b_{t}, && \\
    &0 \leq x_a \leq u_a &&\forall a \in A.
\end{aligned}
\end{equation}$$

By default we solve the path formulation given by:

$$\begin{equation}\tag{GMCF-P}
\begin{aligned}
    \min_{x}\quad &\sum_{P \in \mathcal{P}} c_P\,x_P, & \\
    \text{s.t.}\quad &\sum_{P \in \mathcal{P}} x_P = -b_{t}, & \\
    &\sum_{P \in \mathcal{P}_{a}} \mu_{P, a}^{-1}\, x_P \leq u_a &&\forall a \in A, \\
    &x_P \geq 0 &&\forall P \in \mathcal{P},
\end{aligned}
\end{equation}$$

where the pricing problem (a generalized shortest path problem) is solved by dynamic programming. The column generation can be initialized by activating a greedy heuristic with `heuristics/greedypaths/freq = 0` (run in root node). The dynamic separation of the capacity constraints can be activated with `gmcf/lazycapconss = true`.

## License

Apache License, Version 2.0

## Authors

Jonas Alker & Marc E. Pfetsch
