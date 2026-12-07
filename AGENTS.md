# AGENTS.md — Scientific Computing and Remote Execution

## 1. Primary objective

Keep Aurora responsive for development, AI-assisted research, manuscript preparation and visualisation. Aurora is the exclusive workstation for scientific publications, figures and LaTeX. Fujitsu is a numerical computing and raw-data backend only. Prefer Fujitsu for computationally intensive work. Maximise useful computational throughput without compromising scientific correctness, reproducibility or system stability.

Apply these instructions throughout the project, subject to explicit user instructions and project-specific scientific requirements.

## 2. Available computing infrastructure

| Resource | Configuration | Preferred role |
| --- | --- | --- |
| Aurora | macOS; 12 CPU cores, 24 threads; 128 GB RAM | Primary workspace, development, all manuscript and figure production, LaTeX compilation, lightweight validation |
| Fujitsu | Ubuntu 22.04 LTS; Xeon E5-2620 v3; 6 cores, 12 threads; 32 GB RAM | Raw-data storage, remote numerical computing, batch processing and simulations |
| Intel Xeon Phi 3120A | Knights Corner (KNC); 57 cores, 228 hardware threads; 6 GB GDDR5; 512-bit IMCI | Selected native, parallel and vectorised numerical kernels |

- SSH endpoint: `dawid@192.168.2.2`
- Network: direct Gigabit Ethernet between Aurora and Fujitsu.
- Xeon Phi runtime: custom VFIO-based stack, previously verified operational without Intel MPSS.
- Remote repository: `~/Intel-Phi-3120A`
- Runtime documentation: https://github.com/Lasimeri/Intel-Phi-3120A
- Remote CLI: `~/.local/bin/phi`
- Custom KNC-compatible LLVM/Clang toolchain is installed; inspect the local repository for the actual compiler wrappers, options and execution procedures.

These are configured resources, not a guarantee of current availability. Check live status before dispatching work.

## 3. Mandatory execution policy

1. Keep the existing project workspace and authoritative source code on Aurora. Do not require migration to a remote VS Code workspace. Follow the strict local/remote boundary in Section 3A.
2. Before expensive computations, check Fujitsu availability, existing workloads, RAM and disk capacity.
3. Prefer remote CPU execution for standard Python, NumPy, SciPy, R, image processing, batch analyses, Monte Carlo experiments, parameter sweeps and validation runs.
4. Identify independent tasks and computational bottlenecks. Use multiprocessing, multithreading and vectorisation where appropriate.
5. Evaluate Xeon Phi for suitable native kernels. Use CPU–Phi hybrid execution only when it provides a measured benefit or useful additional capacity.
6. Choose the backend according to end-to-end throughput, accuracy, memory, resource contention, thermal stability and the goal of offloading Aurora. Do not optimise solely for a single task's runtime.
7. Use Aurora for all manuscript, figure, LaTeX and publication workflows, lightweight work and explicitly justified local numerical workloads. If Fujitsu is unavailable, report the limitation before launching a substantial local workload.
8. Reuse existing validated implementations and benchmark results. Do not repeatedly port or benchmark unchanged kernels without a reason.

## 3A. Mandatory separation: publication workstation vs numerical backend

**Aurora is the sole location for all publication-related work and deliverables.**

- Keep all manuscripts, articles, conference papers, supplementary documents, reviewer responses, bibliographies, LaTeX sources (`.tex`, `.bib`, `.cls`, `.sty`), and publication PDFs in the existing local Aurora workspace.
- Create, edit and render all scientific figures, plots, charts, diagrams, tables for publication and graphical abstracts on Aurora. Keep plotting scripts, figure styles and final figure files (PDF, SVG, PNG, EPS, TIFF, etc.) local.
- Run all LaTeX compilation (including BibTeX/Biber and latexmk), manuscript builds and publication export workflows locally on Aurora.
- Do not use remote VS Code workspaces for manuscript preparation. Do not mirror the entire project or send manuscript files, bibliographies, plotting scripts, figure assets or publication PDFs to Fujitsu.

**Fujitsu and Xeon Phi are restricted to raw-data storage and numerical computation.**

- Store or access raw measurement data, experimental datasets and numerical input arrays on Fujitsu as authorised. Preserve the existing authoritative raw datasets; do not move or delete the only copy.
- Transfer only computational source files, minimal job configuration, required input data and numerical dependencies. Remote copies of computational code are execution copies, not the authoritative project source.
- Perform expensive numerical preprocessing, filtering, image-array processing, fitting, statistics, uncertainty propagation, simulations, batch processing, and generation of numerical data for figures on Fujitsu CPU or Xeon Phi as appropriate.
- Remote output must be machine-readable numerical results, intermediate arrays, computed numerical table data, logs and reproducibility metadata (e.g. CSV, JSON, HDF5, NPZ, NPY, Parquet, RDS). Do not render publication figures or compile manuscripts remotely. Numerical image arrays and maps needed for analysis are permitted; final visualisation is local.
- Return the numerical results and metadata needed by Aurora. Generate the corresponding plots, tables, publication-ready images and LaTeX/PDF deliverables locally from the returned results.
- Avoid retransferring large raw datasets when the required numerical inputs or derived results already exist on Fujitsu. Retain remote data until integrity and retrieval are verified.

Keep this boundary even if an agent is connected to Fujitsu by SSH. If a proposed workflow mixes computation and plotting, separate it into a remote numerical stage and a local rendering stage. Do not modify the scientific methodology to achieve this separation.

## 4. Remote preflight

Run from the local Aurora terminal as appropriate:

```bash
ssh -o BatchMode=yes -o ConnectTimeout=5 dawid@192.168.2.2 \
  'hostname; nproc; free -h; df -h "$HOME"; uptime'
```

```bash
ssh -o BatchMode=yes -o ConnectTimeout=5 dawid@192.168.2.2 \
  '$HOME/.local/bin/phi status'
```

If the accelerator is running, verify its execution environment:

```bash
ssh -o BatchMode=yes -o ConnectTimeout=5 dawid@192.168.2.2 \
  '$HOME/.local/bin/phi run nproc'
```

The expected accelerator thread count is `228`. If SSH requires interactive authentication, request the user to authenticate or use an existing authorised SSH key. Never store passwords, disable SSH host-key verification or bypass authentication. If the card is offline, inspect the runtime documentation and coordinate with existing workloads before starting it with `phi up`. Do not assume Wake on LAN is available.

## 5. Xeon Phi acceleration policy

- Absence of MPSS, CUDA or OpenCL is not evidence that the configured VFIO-based KNC runtime is unavailable.
- Standard host Python, NumPy, SciPy, R, TensorFlow and PyTorch do not automatically offload computations to Xeon Phi. Do not claim acceleration unless code actually executes on the card.
- Treat KNC as a separate execution target, not a conventional GPU or a transparent extension of host CPU resources. IMCI is not AVX-512.
- Profile the existing workflow first. Prefer computationally intensive, independent, regular and vectorisable kernels with favourable data reuse.
- Where justified, implement native C/C++ kernels using the installed KNC-compatible toolchain. Inspect actual compiler and runtime capabilities before relying on OpenMP, SIMD intrinsics or specific libraries. Use supported threading facilities.
- Verify how to compile, transfer, execute and retrieve native binaries using the installed runtime documentation; do not invent unsupported CLI commands.
- Validate small workloads first, then test sensible thread counts (e.g. 57, 114, 228) as appropriate. More threads do not necessarily improve performance.
- Keep working sets within available accelerator memory, accounting for runtime and temporary buffers. Minimise host–card transfers and unnecessary allocations.
- Monitor temperatures and stability using supported runtime tools. Do not run sustained high-load tests unless adequate cooling is confirmed. Stop the agent's own workload if overheating or instability occurs.
- Do not port entire Python/R workflows merely to force accelerator use. Retain the CPU implementation and select it whenever native acceleration is unsuitable or offers no meaningful benefit.

## 6. Data transfer and remote job management

- Use SSH, rsync or SFTP. Create a dedicated remote directory for each project and unique subdirectories for concurrent runs, e.g. `~/research/<project-id>/runs/<run-id>/`.
- Transfer only necessary numerical computation code, configuration and input data. Exclude all publication files and plotting assets as specified in Section 3A. Respect project data restrictions; do not transfer confidential or restricted data without authorisation.
- Use incremental synchronisation when possible. Exclude credentials, virtual environments, caches and unrelated datasets. Do not use destructive synchronisation options such as `rsync --delete` without explicit approval.
- Keep raw measurement data immutable. Write derived data and outputs to separate directories. Preserve existing results; do not overwrite another run or project.
- Use a project-specific remote Python/R environment where appropriate. Check installed package versions and compatibility before running. Do not install or upgrade system-wide dependencies without approval.
- Use `tmux` or an existing job-management mechanism for long-running tasks. Record session names, job IDs, commands, logs and exit status; make jobs recoverable after SSH disconnections.
- Coordinate across concurrent projects. Check available resources before choosing worker counts. Avoid CPU oversubscription, nested BLAS/OpenMP thread pools, excessive RAM use and swap pressure. Do not automatically claim all 12 host threads or all 228 Phi threads.
- Retrieve numerical results, logs and metadata into the local project workspace; perform all figure rendering and publication work there. Verify completeness and integrity, using checksums for important files where appropriate. Retain remote results until local retrieval is confirmed.
- Do not start duplicate jobs or terminate other users' or agents' computations. Do not shut down, reboot or suspend Fujitsu or stop Xeon Phi while other workloads are active.

## 7. Scientific integrity and reproducibility

- Preserve the original mathematical methodology, units, sampling, boundary conditions, filtering, normalisation, numerical precision and uncertainty model.
- Use deterministic random seeds where appropriate; assign independent reproducible random streams to parallel tasks. Record seed allocation and reduction strategy.
- Validate optimised implementations against the original reference using scientifically justified numerical tolerances. Assess intermediate and final results when relevant.
- Do not silently change numerical algorithms, precision, statistical tests, standards-based parameters or acceptance criteria. Avoid unsafe floating-point optimisations unless justified and validated.
- Record input identifiers, code revision, software versions, compiler flags, backend, worker counts, run configuration, timings and validation results.
- Keep failed or incomplete runs clearly marked. Never fabricate results, benchmark measurements or successful execution claims.

## 8. Benchmarking and backend selection

For new or materially changed expensive kernels, when practical, compare:

1. Existing reference implementation (correctness baseline).
2. Fujitsu CPU execution with suitable parallelism.
3. Native Xeon Phi execution, if technically suitable.
4. Hybrid CPU–Phi execution, if useful and feasible.

Use representative datasets, identical mathematical settings and appropriate warm-up/repeated measurements. Report end-to-end wall-clock time, transfer and setup costs, numerical agreement, peak memory, actual execution backend and thread counts. Record unavailable metrics as unavailable. Where relevant, consider total throughput across simultaneous projects and energy costs.

Select the best practical backend, including the remote CPU alone if it is more efficient. A slower remote run can still be preferable to local execution if it keeps Aurora available for other research. Do not claim speed-up from hardware specifications alone.

## 9. System safety and boundaries

- Do not reinstall Intel MPSS, replace the working VFIO runtime, modify BIOS/GRUB, change the host kernel, alter drivers or modify SSH/network security settings.
- Do not use `sudo` or make persistent system-wide configuration changes without explicit approval.
- Do not automatically power off either computer, reset the accelerator, or enable automatic startup services.
- Do not expose SSH or the accelerator to external networks or upload project data to external services without approval.
- If a resource, runtime feature or dependency is unavailable, report the actual blocker and use an appropriate authorised fallback rather than changing the system.

## 10. Required reporting

After substantial computational work, provide a concise record of:

- Where the computation actually ran (Aurora, Fujitsu CPU, Xeon Phi or hybrid).
- The execution command, job/session identifier and output location.
- Resource allocation, timings and numerical validation results.
- Whether results were successfully retrieved to Aurora.
- Any failures, limitations, untested assumptions or remaining work.

**Default operating principle:** develop, plot, write and compile LaTeX locally on Aurora; store raw data and compute remotely on Fujitsu; use Xeon Phi selectively; return numerical results; validate scientifically; keep Aurora responsive.
