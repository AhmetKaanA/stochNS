# Low-Rank Monolithic Stochastic Galerkin Solver for the  Navier–Stokes Equations

This repository is a MATLAB research code for stochastic, unsteady, incompressible Navier–Stokes equations with uncertain viscosity to implement the methods from the manuscript

> Ahmet Kaan Aydin and Bedřich Sousedík, *A Mean-Informed Low-Rank Monolithic Stochastic Galerkin Solver for the Unsteady Navier–Stokes Equations*, preprint, 2026.

The code constructs a generalized polynomial chaos (gPC) discretization of a lognormal viscosity field, assembles an all-at-once time-dependent finite-element problem, and compares three uncertainty-quantification approaches:

- Monte Carlo sampling (MC),
- stochastic collocation on a sparse grid (SC), and
- a tensor-traindecomposition based low-rank stochastic Galerkin finite-element method (TT-SGFEM).

The TT-SGFEM solver uses Picard linearization, an outer low-rank TT-GMRES iteration, and an optional inner TT-GMRES preconditioner. A deterministic mean solution can supply both a nonuniform time grid and the initial approximation for the stochastic solve.


## Running the solvers

**Quick figure generation from existing results:** 
1. Start MATLAB in the repository root.
2. Run

```matlab
go_show_results
```

By default, [`go_show_results.m`](go_show_results.m) loads the newest `*_results.mat` file under [`results/`](results/) and opens all available figures. By default the repository includes the following results file that is used for the manuscript:

```text
results\manuscript_nc4_b8_Re100_lognormal_KL2PK6P3_CoV10_results.mat
```
**Generating new results** Following steps can be taken to generate solutions to problem with different parameters.
1. Edit [`config.m`](config.m). This is the central location for the problem setup. See the description within the script for details.
2. Start MATLAB in the repository root.
3. Run:
   ```matlab
   go_solver_main
   ```
4. When the run is complete, generate figures with:
   ```matlab
   go_show_results
   ```

The main workflow is

```text
setup config.m and run go_solver_main.m
   |
   +-- generate/load FEM and gPC (mdata/)
   |
   +-- Monte Carlo -----+
   +-- collocation -----+--> combined MAT result (results/)
   +-- TT-SGFEM --------+   (one system, or one per time window)
                              |
                              +--> figures (run go_show_results.m)
```




## Result files

Each combined result MAT file contains:

| Variable | Contents |
|---|---|
| `fem` | mesh, boundary data, finite-element operators, stochastic viscosity matrices, gPC couplings, and time operators |
| `params` | physical parameters, stochastic settings, time grid, tolerances, solver choices, samples, and QoI indices |
| `dof` | velocity, pressure, time, stochastic-basis, and expansion dimensions |
| `sol` | deterministic initialization and any enabled MC, SC, and TT-SGFEM solutions and histories |

Depending on the enabled methods, `sol` can include:

- `usol_det_base` and `usol_det` for deterministic mean initialization,
- `usol_MC` and `sQoI_u_MC`,
- `usol_SC` and `sQoI_u_SC`,
- `usol_SGtt`,
- `rel_residuals_SGtt`, and
- `rel_ranks_SGtt`.

The MC checkpoint is stored separately as `results/<data-name>_MC_checkpoint.mat`.

## Visualization

The settings at the top of [`go_show_results.m`](go_show_results.m) control which plots are created, the selected solution field and time step, the PDF quantity of interest, figure visibility, and export formats.

| Manuscript figure | Generated content | 
|---|---|
| Figure 3 | individual and accumulated time steps |
| Figures 4 and 5 | mean and variance of horizontal velocity, vertical velocity, and pressure; six contour panels in total |
| Figure 7 | PDF at one configured point/time combination |
| Figure 8 (right) | outer GMRES residual histories for each Picard iteration | 
| Figure 9 | heat map of inner iteration counts reconstructed from stored inner residual histories | 
| Figure 10 | TT ranks at the last GMRES iteration and the last Picard iteration  |

The contour plots use the final time by default. Set `settings.timeStep` to another one-based time-step index to inspect an earlier state. The PDF plot defaults to one saved point/time combination through `settings.pdfQoiIndex`.

## Common Settings
Common options on the `config.m` include following.

- **Reusing the included FEM data** `params.new_dataQ = 1` regenerates the narrow-channel mesh, stochastic viscosity expansion, gPC coupling tensors, and finite-element matrices. Setting this option `0` would allow to reuse exustung data file. Please set the name of the file by changing `params.dataFileName`
- **Time grid and initialization** 
  - `params.sequential_initQ = 0` uses the prescribed uniform step size `params.dt`, the specified number of steps `dof.nt`, and a zero stochastic initial approximation. 
  - `params.sequential_initQ = 1` informs time steps by sequential solution of mean problem. The deterministic result is cached under `results/deterministic/`.
- **Time windows** `params.windowsQ = 1` (default) splits the time grid into consecutive windows and solves one all-at-once TT system per window ([`solve_NS_SGtt_windows.m`](stochastic/solve_NS_SGtt_windows.m)). The last velocity of a window is the initial condition of the next. A window has at most `params.win_max_steps` steps (10), and its length is at most `params.win_kappa` (4) times tau* = h/U_max, the time the fastest mean flow needs to cross one element ([`time_windows.m`](common_scripts/time_windows.m), [`mean_flow_time_scale.m`](common_scripts/mean_flow_time_scale.m)). With `params.meanStartQ = 1` each window starts from the mean trajectory, a backward Euler solve at the mean viscosity on the same grid ([`solve_NS_det_seq.m`](deterministic/solve_NS_det_seq.m)). `params.windowsQ = 0` solves one system for the whole interval, as before.
## Repository layout

```text
master/
├── config.m                 central model and solver configuration
├── go_solver_main.m         solver
├── go_show_results.m        visualization
├── data/                    FEM, and gPC data assembly
├── deterministic/           deterministic solvers
├── stochastic/              MC, SC, and TT-SGFEM solvers
├── common_scripts/          gPC and TT/CP scripts,
│   └── sample_gpc/          gPC sampling routines
├── visual/                  ResultFigures plotting class
├── mdata/                   FEM and stochastic input MAT files
├── results/                 combined results, and figures
└── external_toolboxes/
    ├── TT-Toolbox-2.3/      complete vendored TT-Toolbox release
    ├── tensor_toolbox_v3_6/ complete vendored Tensor Toolbox release
    └── ifiss_scripts/       selected and locally adapted IFISS routines
```

## Third-party software and toolboxes

The external software is included to preserve the numerical environment used by this research. It is not authored or relicensed by this project. Following toolboxes are vendored in this repository under `external_toolboxes/`

| Component | Extent and use in this repository  |
|--------------------|---|
|  [TT-Toolbox v2.3](https://github.com/oseledets/TT-Toolbox/releases/tag/v2.3) |   Complete toolbox is included under `external_toolboxes/`;  TT tensor/matrix storage, algebra, products, and truncation |
|  [Tensor Toolbox v3.6](https://gitlab.com/tensors/tensor_toolbox/-/tags/v3.6)| Complete toolbox is included under `external_toolboxes/`; CP/Kruskal tensor representation and decomposition, including `ktensor` and `cp_als` |
| [IFISS project](https://personalpages.manchester.ac.uk/staff/david.silvester/ifiss/) | Selected scripts are included under `external_toolboxes/`  |

The PDF figures in visualization uses `ksdensity` function from Statistics and Machine Learning Toolbox.

## References

1. A. K. Aydin and B. Sousedík, “A Mean-Informed Low-Rank Monolithic Stochastic Galerkin Solver for the Unsteady Navier–Stokes Equations,” preprint, 2026.


2. H. C. Elman and T. Su, “A low-rank solver for the stochastic unsteady Navier–Stokes problem,” *Computer Methods in Applied Mechanics and Engineering*, 364, 112948, 2020. [doi:10.1016/j.cma.2020.112948](https://doi.org/10.1016/j.cma.2020.112948)


3. H. C. Elman, A. Ramage, and D. J. Silvester, “Algorithm 866: IFISS, a Matlab toolbox for modelling incompressible flow,” *ACM Transactions on Mathematical Software*, 33(2), Article 14, 2007. [doi:10.1145/1236463.1236469](https://doi.org/10.1145/1236463.1236469)

4. H. C. Elman, A. Ramage, and D. J. Silvester, “IFISS: A computational laboratory for investigating incompressible flow problems,” *SIAM Review*, 56(2), 261–273, 2014. [doi:10.1137/120891393](https://doi.org/10.1137/120891393)

5. D. J. Silvester, H. C. Elman, and A. Ramage, *Incompressible Flow and Iterative Solver Software (IFISS)*, [project website](https://personalpages.manchester.ac.uk/staff/david.silvester/ifiss/). The paper used version 3.7; the selected files distributed here are based on version 3.6.


6. I. V. Oseledets, S. Dolgov, V. Kazeev, D. Savostyanov, O. Lebedeva, P. Zhlobich, T. Mach, and L. Song, *TT-Toolbox*, version 2.3, June 2014. [Release archive](https://github.com/oseledets/TT-Toolbox/releases/tag/v2.3)

7. I. V. Oseledets, “Tensor-Train Decomposition,” *SIAM Journal on Scientific Computing*, 33(5), 2295–2317, 2011. [doi:10.1137/090752286](https://doi.org/10.1137/090752286)


8. B. W. Bader, T. G. Kolda, D. M. Dunlavy, et al., *Tensor Toolbox for MATLAB*, version 3.6, 28 September 2023. [Project website](https://www.tensortoolbox.org/) and [release tag](https://gitlab.com/tensors/tensor_toolbox/-/tags/v3.6)

9. B. W. Bader and T. G. Kolda, “Efficient MATLAB computations with sparse and factored tensors,” *SIAM Journal on Scientific Computing*, 30(1), 205–231, 2007. [doi:10.1137/060676489](https://doi.org/10.1137/060676489)

10. T. G. Kolda and B. W. Bader, “Tensor decompositions and applications,” *SIAM Review*, 51(3), 455–500, 2009. [doi:10.1137/07070111X](https://doi.org/10.1137/07070111X)

## Contact

- Ahmet Kaan Aydin — `aaydin1@umbc.edu`
- Bedřich Sousedík — `sousedik@umbc.edu`

Department of Mathematics and Statistics, University of Maryland, Baltimore County.
