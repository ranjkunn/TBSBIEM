Changelog
#############

The same list is kept in the file ``CHANGELOG.md`` of the repository. Releases, with the data of the paper attached, are on the `releases page <https://github.com/ranjkunn/TBSBIEM/releases>`_.

Version 2.0.0 (December 2026)
*********************************

Release notes
================

Version 2.0.0 corrects the numerical scheme, adds execution on several GPUs with MPI, and comes with tests and revised documentation. It is available from the `release page <https://github.com/ranjkunn/TBSBIEM/releases/tag/v2.0.0>`_.

The archive attached to the release, ``TBSBIEM_v2.0.0_paper_data.tar.gz``, contains the data behind the figures and tables of the paper; its README describes the files.

The update from version 1 to version 2 was carried out by Ranjith Kunnath with the assistance of Claude, an AI assistant made by Anthropic: the corrections to the iteration and the kernel tables, the multi-GPU implementation, the test script and the documentation were prepared in that collaboration and verified by the author on PARAM Rudra.

Corrections to the numerical scheme
======================================

Results obtained with earlier versions should be recomputed.

- **Iteration for the tractions at the current time step.** The convergence measure was computed from uninitialised memory, so that the number of passes was arbitrary; each pass after the first overwrote the stored traction of the previous time step; and the intended test was too loose to trigger a second pass. The iteration now leaves the history unchanged, uses the largest change of any traction component over the fault as its measure, with a tolerance of 1.0e-3 of the initial normal traction, and warns if the limit of 101 passes is reached. It is skipped when the two materials have the same density, for which one pass is exact.
- **Kernel tables.** Two of the three tables (M11, M22) were offset by one entry. The value of M12 at zero argument is now set when tables are read from files.
- **Kernel evaluation.** The tables are computed by Gauss-Legendre quadrature with sine and cosine integrals, about a thousand times faster than before, at the start of each run. Tables read from files are checked against the computed first entry.
- **Interpolation.** Kernel values are taken from the tables by linear interpolation; previously the nearest entry was used.

New capabilities
===================

- **Several GPUs.** The Fourier modes are divided among MPI processes, one per GPU. Only half of the spectrum is stored and convolved.
- **Explicit device memory.** The traction history resides on the GPUs; managed memory is no longer used.
- **Output.** A fields file with rupture time, final slip, peak slip rate and final tractions replaces the periodic snapshots, which are written only on request.
- **Diagnostics.** Number of passes of the iteration and wall-clock time by section in ``status``.

Repository
=============

- ``run_tpv.sh`` creates the folders a run needs; ``tests/run_tests.sh`` checks an installation.
- ``src/Kernel.cuf``, ``src/norms.cuf`` and ``src/global.cuf`` are no longer used.
- The precomputed kernel folders ``TPV*_Kernels`` and ``TEST_Kernels`` are no longer needed, and the tables in them are rejected by the check described above.

Version 1
************

The version described in the manuscript as first submitted: a single GPU, with OpenACC and managed memory.
