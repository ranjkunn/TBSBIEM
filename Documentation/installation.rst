Installation of dependencies
##############################

TBSBIEM needs an NVIDIA GPU with its driver, the NVIDIA HPC SDK, and ``make``. On a cluster the HPC SDK is usually available as a module (for example ``module load nvhpc/25.11``), and nothing on this page is needed. The steps below are for a Debian-based system such as Ubuntu.

Prerequisites
***************

- An **NVIDIA GPU** and the **NVIDIA driver**.
- The **NVIDIA HPC SDK**. It provides everything else the code uses:

  - the ``nvfortran`` compiler, with OpenACC, OpenMP and CUDA Fortran;
  - the CUDA libraries, including cuFFT;
  - an MPI library (``mpif90`` and ``mpirun``).

No separate installation of OpenMP, of GCC or of the CUDA toolkit is required: OpenMP is part of ``nvfortran``, and the CUDA components the code needs are bundled with the HPC SDK.

NVIDIA driver
***************

Install or update the NVIDIA driver first, following the instructions for your distribution; for Ubuntu see https://ubuntu.com/server/docs/nvidia-drivers-installation. Afterwards ::

   nvidia-smi

should list the GPU.

NVIDIA HPC SDK
****************

The installation guide of NVIDIA is at https://docs.nvidia.com/hpc-sdk/hpc-sdk-install-guide/index.html. In short:

Download the installer for your architecture from https://developer.nvidia.com/hpc-sdk-downloads, then extract it and run the installer::

   tar xpfz <tarfile>.tar.gz
   cd <tarfile>
   sudo ./install

Choose the installation location (the default is ``/opt/nvidia/hpc_sdk``) and a single-system installation when asked.

The SDK comes with environment modules. If your system has the ``module`` command, load the SDK with ::

   module use /opt/nvidia/hpc_sdk/modulefiles
   module load nvhpc/<version>

Otherwise add the compilers and the MPI library to the path in your shell configuration file (for example ``~/.bashrc``), replacing ``<version>`` by the installed version::

   export PATH=/opt/nvidia/hpc_sdk/Linux_x86_64/<version>/compilers/bin:$PATH
   export PATH=/opt/nvidia/hpc_sdk/Linux_x86_64/<version>/comm_libs/mpi/bin:$PATH

Check the installation
************************
::

   nvfortran -V
   mpif90 -V
   nvidia-smi

The first two should report the version of the HPC SDK and the third should list the GPU. The code can then be built as described in :doc:`quickstart`.

Number of threads
*******************

The loops on the host use OpenMP. The number of threads is set at run time with ::

   export OMP_NUM_THREADS=8
