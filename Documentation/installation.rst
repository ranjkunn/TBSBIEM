Installation of dependencies
##############################

TBSBIEM needs the NVIDIA HPC SDK, which provides the ``nvfortran`` compiler, an MPI library and cuFFT. On a cluster it is usually available as a module (for example ``module load nvhpc/25.11``), and nothing on this page is needed. The steps below are for installing the dependencies on a Debian-based system such as Ubuntu.

Prerequisites
***************

The following dependencies are required for TBSBIEM:

 - **OpenMP**
 - **NVIDIA HPCSDK** module
 - **CUDA** toolkit


OpenMP Installation
---------------------
For any information on OpenMP installation and usage, one can look into following website: https://www.openmp.org

However, for the sake of completeness of documentation, we provide simple steps for installation of OpenMP in Debian based Linux operating systems. 

To install OpenMP, follow this step-by-step guide. OpenMP is provided through the GCC compiler, and its runtime library (libomp).

Before installing any software, update the package list to ensure all software is current::

   sudo apt update
   sudo apt upgrade

Install GCC, which includes basic OpenMP support. For the latest OpenMP features, also install the libomp-dev package::

   sudo apt install gcc g++ gfortran
   sudo apt install libomp-dev

Check if OpenMP is supported in your GCC compiler by running::

   echo | cpp -fopenmp -dM | grep -i open
   
To control the number of threads that OpenMP will use at runtime, use the following command::

   export OMP_NUM_THREADS=4


The -fopenmp flag enables OpenMP parallelization. 


NVIDIA HPCSDK and CUDA Toolkit Installation
----------------------------------------------
The TBSBIEM code is tested using the nvfortran compiler and GPU acceleration is acheived using OpenACC directives. To enable *nvcc* compiler support, install the NVIDIA HPCSDK and CUDA toolkit provides the environment for building GPU-accelerated applications.

The following webpage has installation and usage instructions for NVIDIA HPCSDK: https://docs.nvidia.com/hpc-sdk/hpc-sdk-install-guide/index.html


The following webpage has installation instructions for CUDA toolkit: https://www.cherryservers.com/blog/install-cuda-ubuntu

We have documented simple steps to the install the NVIDIA HPCSDK and CUDA toolkit in Debian based Linux operating systems. 

NVIDIA HPCSDK
================
Install or update NVIDIA dirvers first. One can use following webpage for the reference:
https://www.server-world.info/en/note?os=Ubuntu_24.04&p=nvidia&f=1

Download the latest tar file installer from the NVIDIA HPCSDK website suitable for Linux x86_64 or ARM architectures from the following webpage: https://developer.nvidia.com/hpc-sdk-downloads


Open a terminal and extract the downloaded package::

   tar xpfz <tarfile>.tar.gz
   
Navigate into the extracted directory and start the installation::

   cd <tarfile>
   sudo ./install

Choose installation location (default is /opt/nvidia/hpc_sdk) and type of installation (single system or network)::

   export NVHPC_SILENT=true  
   export NVHPC_INSTALL_DIR=/opt/nvidia/hpc_sdk
   export NVHPC_INSTALL_TYPE=single
   sudo ./install

After installation, set up environment variables in your shell configuration file (e.g., ~/.bashrc)::

   export PATH=/opt/nvidia/hpc_sdk/Linux_x86_64/<version>/compilers/bin:$PATH
   export MANPATH=/opt/nvidia/hpc_sdk/Linux_x86_64/<version>/compilers/man:$MANPATH

Replace <version> with the installed version directory


CUDA toolkit
=================
Here are the steps to install the CUDA toolkit.

Update the system and install essential packages::

   sudo apt update
   sudo apt install build-essential dkms

Download an appropriate OS and local or network version of CUDA Toolkit installer from following website. https://developer.nvidia.com/cuda-downloads. 

One can use the apt method. For Ubuntu 22.04, as follows::

   wget https://developer.download.nvidia.com/compute/cuda/repos/ubuntu2204/x86_64/cuda-keyring_1.1-1_all.deb
   sudo dpkg -i cuda-keyring_1.1-1_all.deb
   sudo apt-get update
   sudo apt-get -y install cuda

Add CUDA to your environment variables in .bashrc::

   export PATH=/usr/local/cuda/bin${PATH:+:${PATH}}
   export LD_LIBRARY_PATH=/usr/local/cuda/lib64${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}

Reload environment and test::

   source ~/.bashrc
   nvcc -V
   
This should display the installed CUDA version.

