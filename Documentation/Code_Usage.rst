Code Usage
#############
This section demonstrates how to use the code to solve USGS/SECE benchmark problems TPV3, TPV5, TPV6, and TPV7. 


Input files
***************
The input file we created performs an automatic feed of data into the code during execution. One can create a new input file according to the fault plane dimensions, material properties, loads, and output locations, following the example input file given below.

An example input file is given as follows::

   **Problem_Info**
   TPV_No   : Enter the TPV problem being solved (enter TPV3, TPV5, TPV6, and TPV7). Set as TEST if testing any other problem.
   TPV3
   **Fault Geometry**
   L1rpt    : The length of slip-weakening interface/rupture zone  size in X1 direction in mts
   30000.d0
   L3rpt    : The length of slip-weakening interface/rupture zone size in X3 direction in mts
   15000.d0
   Xr_Ratio: Ratio of (rupture zone + barrier zone)  to rupture zone. i.e., (rupture zone + barrier zone)/rupture zone
   2.56d0
   Z_SYMM   : Specify 'T' if symmetric boundary conditions need to be used, else give 'F'. For TPV3 - F  , and for TPV5,TPV6,TPV7 - T.
   F
   **Mesh Info**
   nele1    :  (nele1) Total number of elements in X1-direction (Should be the powers of 2)
   768
   nele3    : Total number of elements in X3-direction (Should be the powers of 2)
   384
   **Material Info**
   Csm      : The shear wave speed of the lower half-space  in m/s
   3464d0
   Cdm      : Dilatational wave speed of lower half-space  in m/s
   6000d0
   Rom      : The density of the lower half-space  in kg/m³
   2670d0
   nu       : Poisson's ratio
   0.25d0
   csratio  : csratio of lower half-space to top half-space
   1.0d0
   cdratio  : cdratio of lower half-space to top half-space
   1.0d0
   Roratio  : Roratio of lower half-space to top half-space
   1.0d0
   **Simulation Info**
   Tend     : Total rupture duration time in seconds
   12d0
   betaa    : Courant parameter (CFL parameter)
   0.3464d0
   gamma    : Non-dimensionalised time step (Refinement in Kernel interpolation.)
   0.005d0
   **Kernel Info**
   input    : Give input as 0 if kernels are to be calculated and stored in the folder ./Kernels
   input    : Give input as 1 if kernels are calculated a priori and stored in folder ./Kernels
   1
   **Background Frictional Properties**
   mus0     :  Static coefficient of friction
   0.677d0
   mur0     :  Dynamic coefficient of friction
   0.525d0
   DeltaC   : Critical slip-weakening distance 
   0.4d0
   ** Background Stresses** T0bg(1),T0bg(2),T0bg(3) in N/m^2
   70d6  -120d6   0d0
   **Nucleation Zone List** (Only rectangular and square nucleation zones are modeled).  Note: x12>x11 and x32>x31
   No_neucles : No.of Nucleation Zones. If no Zones, No_neucles = 0 add nothing. If yes, add lines with x11,x31,x12,x32,tau1, tau2, tau3.
   1
   -1.5d3   -1.5d3  1.5d3   1.5d3  81.6d6 -120d6  0d6
   **Asperity Zone List** (Only circular asperities are modeled)
   No_Asps : No.of Asperity Zones. If no Zones, No_Asps = 0 add nothing. If yes, add No_Asps lines with Asps_x, Asps_y,Asps_radii,Asps_mus0,Asps_mur0.
   0
   ** Coordinates of output station points** x_i Y_i
   NStations: No. of Station points. Followed by the coordinates of the station points in metres
   2
   0d3   3d3
   7.5d3 0d3


Each parameter can be changed, and a new input file can be fed for solving problems.



Kernel Data
***************

The convolution kernels are tabulated once per run. With '0' at the `Pre_Kernels` prompt of the input file (line 43), the code computes the tables at the start of the run, which takes a few seconds, and stores them in a directory named after the problem, for example `TPV5_Kernels`. With '1' it reads the tables stored by an earlier run; this is valid only if the grid, the time step and the duration are unchanged, and the code checks the first entry of the tables against the computed value.

The input files in the repository have '0', which is the recommended setting. Kernel tables written by versions of the code before December 2026 must not be used: two of the three tables were offset by one entry, and the code now rejects them.

Running a Simulation
*********************
The code is provided with input files for the USGS/SCEC benchmark problems TPV3, TPV5, TPV6 and TPV7. Compile the code once::

      cd TBSBIEM/src
      make
      cd ..

and run a problem from the top directory with the script provided::

      ./run_tpv.sh TPV6        # one GPU
      ./run_tpv.sh TPV6 2      # two GPUs, one MPI process per GPU

The script stores the name of the problem in the file **TPV_Problem.in**, creates the directories `./data` and `./TPV6_Kernels`, and starts the executable with `mpirun`. The results are stored in `./data`. To run TPV5 instead, give ``TPV5`` to the script.

The same can be done by hand: write the name of the problem in **TPV_Problem.in**, create the two directories, and run::

      mpirun -np 1 ./TBSBIEM-v2.0.0-MPI

The files written are:

- ``data/<problem>_StationNN.dat``: time, then slip, slip rate and traction for the components 1, 3 and 2, at each station and every time step;
- ``data/<problem>_Fields.dat``: rupture time, final slip, peak slip rate and final tractions over the part of the fault that can slip;
- ``data/<problem>_Input.dat``: echo of the input;
- ``status``: progress, number of passes of the iteration and wall-clock time by section; ``error``: messages.

The memory needed on the GPUs for the traction history is ``24 * N1 * N3 * Nt`` bytes, for a grid of ``N1 x N3`` points and ``Nt`` time steps. If it exceeds the memory of one GPU, use more GPUs; the history is divided equally among them.

Post-Processing
********************* 
We have provided GNUPLOT scripts and the benchmark data for the MDSBI code, covering TPV3, TPV5, TPV6, and TPV7, to plot various field variables at specific station points. The plots generated from the scripts provide a comparison of results from TBSBIEM and MDSBI.

The Python script **make_benchmark_figures.py** in the './Post_Processing' directory draws the station histories and the rupture fronts (contours of the rupture time from the fields file) of TBSBIEM against the reference data, as in the paper; its header gives the usage. The gnuplot scripts described below are kept for the station histories; the contour script needs the snapshots, which are written only if the environment variable ``TBSBIEM_SNAPSHOTS=1`` is set.

For post-processing of results of TBSBIEM, we have provided two gnuplot codes in the './Post_Processing' directory. The first code **TPV_Contour_Plots.pg** creates the contour for slip, slip-rate, :math:'\ tau_1, \tau_2` and :math:'\ tau_3` with a time interval of 0.5 Seconds. The second code, **TPV_Station_Plots.pg**, will generate a comparison of field variables at station points with MDSBI results.

You can use the following command to generate the contour plots::

   gnuplot TPV_Contour_Plots.pg

You can use the following command to generate the plots of field variables at different stataion points::

   gnuplot TPV_Station_Plots.pg

.. For a quick plotting one can use the gnuplot script given below to plot the contour plots on the fault plane as::

..   for i in {0001..0015}; do    gnuplot -e "set terminal jpeg; set hidden3d; set xlabel 'x1 (km)'; set ylabel 'x3 (km)'; set zlabel 'Slip (m)'; set xrange [-15:15]; set yrange [-7.5:7.5];   set zrange [0.0:0.5]; set cbrange [0.0:0.5]; set view map; splot './data/TPV3_Out$i.dat' u 2:3:4 ps 0.1 palette" > Slip_Top$i.jpeg; done 
   
.. The example script generate a contour plot of rupture front with duration intervel of 0.5 Sec on  the fault plan for TPV3 benchmark problem.

.. Or we have given gnuplot script in './Post_Processing' directory using which one can generate the contour plot with time intervel of 1 Sec. One need to change the variable *Problem_no* to respective TPV problem required to plot out of 3,5,6 and 7.

.. One can create an interesting video using ffmpeg cammand as::

..    ffmpeg -r 10 -i Slip_Top%04d.jpeg  -vf "fps=10" Slip_Top.mp4
   
**Note:** To plot these figure and the video generation one needs to install gnuplot and ffmpeg. The installation commands are as follows::

   sudo apt update
   sudo apt upgrade
   sudo apt install gnuplot  
   sudo apt install ffmpeg -y
