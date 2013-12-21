Ross’ point: The first line in my configure script is “rm -f CMakeCache.txt”. Otherwise, I’d never remember to delete it. 

 




1) Download and install the binary release of CMake:

    http://www.cmake.org/cmake/resources/software.html

     You require CMake 2.8 or higher.
     If the system has an older version of CMake installed centrally, 
1-1) Install the latest version (2.8.3) on your /home, /work, /scratch or /wherever-you-like  directory.
     To compile cmake, all you need to do is:

     wget http://www.cmake.org/files/v2.8/cmake-2.8.3.tar.gz
     tar xvfz cmake-2.8.3.tar.gz
     cd cmake-2.8.3
     ./bootstrap --prefix=/work/alirezan/cmake   (this is where the CMake will be installed)
     gmake
     gmake install


1-2) Then you need to put the path to your new cmake first in your $PATH so that it is found before the old version:
     type   export PATH=/the_CMakeInstallation_top_dir/cmake/bin:$PATH   at the prompt
     e.g.   export PATH=/work/alirezan/cmake/bin:$PATH 
1-3) Type “which cmake”.  Make sure you get the cmake in the directory placed in your path from the previous step.
1-4) Now type “cmake --version”.  If this worked, it should be 2.8.3 

 

2) download  Trilinos

3) unpack

4) Create another build directory (your_build_directory)

5) cd your_build_directory

6) ../trilinos_Source_directory/sampleScripts/your_cmake_configure

7) make

This may take very long, more than ten minutes for some files depending on compilers....
So if you are connecting remotely, your ssh session may time out.
To prevent this, you can add the following line to your  /etc/ssh/sshd_config   file

ClientAliveInterval 60


For more details, refer to:
http://madphilosopher.ca/2005/07/an-ssh-keep-alive-tip/
http://ubuntuforums.org/showthread.php?t=831372


8) install
   Before step 6 make sure that you have defined the following parameter in your cmake file:
   -D CMAKE_INSTALL_PREFIX:PATH=your_installation_directory \
   for example: -D CMAKE_INSTALL_PREFIX:PATH=/usr/local/trilinos-10.6.1__Install_01 \

   Otherwise install  will copy  /include and /lib  directories directly into your  /usr/local  directory


9) add this to your  /etc/bashrc file:

# Trilinos-10.4.1__Install_01
export PATH=/usr/local/your_installation_directory/include:/usr/local/your_installation_directory/lib:$PATH


For Running Your Own Example::
=============================

10) create a directory (your_example)

11) copy the desired  Makefile.export.Epetra   from   /usr/local/your_installation_directory/include   to   /your_example/   directory 


...) export PATH=/usr/local/trilinos-10.6.1__Install_mpi_wrapper_debug/include:/usr/local/trilinos-10.6.1__Install_mpi_wrapper_debug/lib:$PATH
...) export PATH=/work/alirezan/hound/The_Trilions_Project/trilinos-10.6.1__Install_mpi_wrapper_debug/include:/work/alirezan/hound/The_Trilions_Project/trilinos-10.6.1__Install_mpi_wrapper_debug/lib:$PATH


12) copy the attached  makefile    to  /your_example/ directory

13) Add your example code into a file called main.cpp 

14) gmake

15) Enjoy the Trilinos :)





These are explained in detail at:
=================================

http://trilinos.sandia.gov/Trilinos10CMakeQuickstart.txt

http://code.google.com/p/trilinos/wiki/TrilinosHandsOnTutorial

