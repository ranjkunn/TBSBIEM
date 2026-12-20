Examples
#############

USGS/SCEC benchmark problems
*********************************

The input files of the benchmark problems TPV3, TPV5, TPV6 and TPV7 are in the directory ``Input_files`` of the repository, and the reference data used for comparison are in ``Post_Processing``. Each problem is run with::

  ./run_tpv.sh TPV5

and the results are plotted as described in :doc:`Code_Usage`.

The memory needed on the GPUs for the traction history is ``24 * N1 * N3 * Nt`` bytes, where ``N1 x N3`` is the grid of the computation and ``Nt`` the number of time steps. The grids used in the paper and the number of 80 GB GPUs they need are:

=========  ==============  ============  ======
Problem    Grid spacing    ``nele1``     GPUs
=========  ==============  ============  ======
TPV3       50 m            1536          2
TPV5       50 m            1536          2
TPV6       50 m            2400          8
TPV7       75 m            2000          8
=========  ==============  ============  ======

With the input files as provided (``nele1 = 768`` for TPV3 and TPV5, ``512`` for TPV6 and TPV7) each problem fits on one GPU.
