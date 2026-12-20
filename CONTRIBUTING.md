# Contributing to TBSBIEM

Reports of problems and proposals for changes are welcome.

## Reporting a problem

Open an issue at https://github.com/ranjkunn/TBSBIEM/issues and include:

- the version of the code (tag or commit) and of the NVIDIA HPC SDK, and the GPU model;
- the input file, or the benchmark name and the lines of the input file you changed;
- the number of MPI processes and GPUs;
- the files `status` and `error` of the run, and the output of the build if it failed.

## Proposing a change

1. Fork the repository and create a branch for the change.
2. Build the code and run the tests from the top directory:

   ```
   cd src && make && cd ..
   tests/run_tests.sh
   ```

   All checks should pass. If two GPUs are available, the tests also compare one and two MPI
   processes, which must give identical output files.
3. If the change is meant to alter the results (for example a change of the numerical scheme),
   say so in the pull request, explain why, and update the reference values with
   `tests/run_tests.sh --update`. A change that is not meant to alter the results must leave
   the comparison with the reference values passing.
4. Open a pull request against the main branch, with a short description of what was changed
   and how it was tested.

## Conventions

- Fortran free form; CUDA Fortran is used only for the device arrays passed to cuFFT, and the
  convolution uses OpenACC directives only.
- Keep the output formats of the station and fields files unchanged, or update the scripts in
  `Post_Processing/` and the tests in the same change.
- Do not commit output folders (`data/`, `*_Kernels/`, `tests/work/`).
