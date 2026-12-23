.. TBSBIEM documentation master file, created by
   sphinx-quickstart on Thu Aug 28 15:51:46 2025.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

TBSBIEM
############

TBSBIEM is an open-source Fortran code for the simulation of spontaneous 3D dynamic rupture propagation on a planar homogeneous or bi-material interface based on 3D Spectral Boundary Integral Equation Method (SBIEM) by `Gupta and Ranjith (2024) <https://doi.org/10.1002/nag.3632>`_. This method is based on the traction formulation of SBIEM, where elastodynamic convolutions are performed of the traction history at the interface. The key advantage of this formulation is that it requires half the convolution integrals to solve the dynamic ruture of bi-material interface problems when compared to that of the displacement formulation. In addition, all convolution kernels are expressed in closed form for the bi-material interface problem, whereas some kernels are evaluated numerically in the displacement formulation. 

The time convolution is evaluated on GPUs with OpenACC, and the Fourier modes are divided among MPI processes, one per GPU, so that a computation can use several GPUs. The loops on the host use OpenMP, and the cuFFT library is used for the Fast Fourier Transform.

.. admonition:: Try it in your browser

   The `rupture explorer <https://ranjkunn.github.io/explorer.html>`_ runs the method of TBSBIEM on your own device, with nothing to install. Paint patches of stress and friction on a fault, choose the rock on each side, and watch the rupture spread; stations can be placed to record slip rate, stress and slip. It uses a coarse grid and is meant for exploring, not for quantitative results. For those, use the code itself, starting from :doc:`quickstart`.

..
.. ################
.. Document Title
.. ################

.. Section Heading
..    ***************

.. Subsection Heading
.. ------------------
.. Subsection Heading
.. ==================
.. Sub-subsection Heading
.. ~~~~~~~~~~~~~~~~~~~~~~


.. toctree::
   :maxdepth: 4
   :caption: Table of Contents:

   ./quickstart
   ./installation
   ./Code_Usage
   ./Formulation
   ./examples
   ./changelog
   ./publications
   ./citing
   ./authors
