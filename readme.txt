Compiling:
    mp3.f90 can be compiled with gfortran using the following command:
    gfortran precision.f90 incompressible.f90 mp3.f90 -llapack -lopenblas -O3 -o mp3

Running:
    mp3.exe can be run with inputs formatted as follows:
    ./mp3 [x] [t] [end] [mach] [output]
    [x] = number of grid points (in both directions)
    [t] = time step size
    [mach] mach number
    [end] = end time t
    [output] = output directory and file name where the .txt file of data will be saved
    example: ./mp3 100 0.001 1.0 0.025 ./test.txt

Assignment organization:
    Running partf/partf.py and partg/partg.py will generate the plots shown in the report.
