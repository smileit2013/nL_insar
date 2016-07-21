@echo on

@set MATLABROOT=C:\Program Files\MATLAB\R2013a

@set SRC=sarprintf.c sarwaitbar.c ../../algos/noiseest/noiseest.c ../../algos/noisegen/noisegen.c ../../algos/carfilter/fltdilate.c ../../algos/carfilter/sargausscar.c ../../algos/carfilter/fltboxcar.c ../../algos/carfilter/sardiskcar.c ../../algos/carfilter/sarboxcar.c ../../algos/nlsar/sarsim_glrwishart.c ../../algos/nlsar/sarsim_klwishart.c ../../algos/nlsar/getweights.c ../../algos/nlsar/sarsimstats.c ../../algos/nlsar/sarsim_geowishart.c ../../algos/nlsar/phi.c ../../algos/nlsar/nlsar.c ../../algos/nlsar/spirale.c ../../tools/sarwaitbar.c ../../tools/matrixtools.c ../../tools/sarprintf.c ../../tools/sarerror.c ../../tools/inv_func.c ../../data/iosar.c ../../data/ioxima.c ../../data/iobin.c ../../data/sardata.c ../../data/sar2rgb.c ../../data/rgbdata.c ../../data/iorat.c ../../data/ionetpbm.c ../../data/fltdata.c

cd ..\interfaces\mex

gcc -m64 -shared -I..\.. -I"%MATLABROOT%\extern\include" -o sar2rgb.mexw64 -DMATLAB_MEX_FILE -Wl,--export-all-symbols %SRC% sar2rgb.c -L"%MATLABROOT%\bin\win64" -L"%MATLABROOT%\extern\lib\win64\microsoft" -L..\..\lib -lmex -lmx -lmwlapack -lmwblas -leng

gcc -m64 -shared -I..\.. -I"%MATLABROOT%\extern\include" -o sarboxcar.mexw64 -DMATLAB_MEX_FILE -Wl,--export-all-symbols %SRC% sarboxcar.c -L"%MATLABROOT%\bin\win64" -L"%MATLABROOT%\extern\lib\win64\microsoft" -L..\..\lib -lmex -lmx -lmwlapack -lmwblas -leng

gcc -m64 -shared -I..\.. -I"%MATLABROOT%\extern\include" -o sardiskcar.mexw64 -DMATLAB_MEX_FILE -Wl,--export-all-symbols %SRC% sardiskcar.c -L"%MATLABROOT%\bin\win64" -L"%MATLABROOT%\extern\lib\win64\microsoft" -L..\..\lib -lmex -lmx -lmwlapack -lmwblas -leng

gcc -m64 -shared -I..\.. -I"%MATLABROOT%\extern\include" -o sargausscar.mexw64 -DMATLAB_MEX_FILE -Wl,--export-all-symbols %SRC% sargausscar.c -L"%MATLABROOT%\bin\win64" -L"%MATLABROOT%\extern\lib\win64\microsoft" -L..\..\lib -lmex -lmx -lmwlapack -lmwblas -leng

gcc -m64 -shared -I..\.. -I"%MATLABROOT%\extern\include" -o sargetweights.mexw64 -DMATLAB_MEX_FILE -Wl,--export-all-symbols %SRC% sargetweights.c -L"%MATLABROOT%\bin\win64" -L"%MATLABROOT%\extern\lib\win64\microsoft" -L..\..\lib -lmex -lmx -lmwlapack -lmwblas -leng

gcc -m64 -shared -I..\.. -I"%MATLABROOT%\extern\include" -o sarhomogeneous.mexw64 -DMATLAB_MEX_FILE -Wl,--export-all-symbols %SRC% sarhomogeneous.c -L"%MATLABROOT%\bin\win64" -L"%MATLABROOT%\extern\lib\win64\microsoft" -L..\..\lib -lmex -lmx -lmwlapack -lmwblas -leng

gcc -m64 -shared -I..\.. -I"%MATLABROOT%\extern\include" -o sarinfo.mexw64 -DMATLAB_MEX_FILE -Wl,--export-all-symbols %SRC% sarinfo.c -L"%MATLABROOT%\bin\win64" -L"%MATLABROOT%\extern\lib\win64\microsoft" -L..\..\lib -lmex -lmx -lmwlapack -lmwblas -leng

gcc -m64 -shared -I..\.. -I"%MATLABROOT%\extern\include" -o sarjoin.mexw64 -DMATLAB_MEX_FILE -Wl,--export-all-symbols %SRC% sarjoin.c -L"%MATLABROOT%\bin\win64" -L"%MATLABROOT%\extern\lib\win64\microsoft" -L..\..\lib -lmex -lmx -lmwlapack -lmwblas -leng

gcc -m64 -shared  -I..\..\win64\include -I..\.. -I"%MATLABROOT%\extern\include" -o sarnlsar.mexw64 -DMATLAB_MEX_FILE -Wl,--export-all-symbolss %SRC% sarnlsar.c -L"%MATLABROOT%\bin\win64" -L"%MATLABROOT%\extern\lib\win64\microsoft" -L..\..\lib  -L..\..\win64\lib -lgfortran -lmex -lmx -lmwlapack -lmwblas -leng -DOMP -fopenmp

gcc -m64 -shared  -I..\..\win64\include -I..\.. -I"%MATLABROOT%\extern\include" -o sarnlstats.mexw64 -DMATLAB_MEX_FILE -Wl,--export-all-symbols %SRC% sarnlstats.c -L"%MATLABROOT%\bin\win64" -L"%MATLABROOT%\extern\lib\win64\microsoft" -L..\..\lib  -lmex -lmx -lmwlapack -lmwblas -leng -DOMP -fopenmp

gcc -m64 -shared  -I..\..\win64\include -I..\.. -I"%MATLABROOT%\extern\include" -o sarnlstats_free.mexw64 -DMATLAB_MEX_FILE -Wl,--export-all-symbols %SRC% sarnlstats_free.c -L"%MATLABROOT%\bin\win64" -L"%MATLABROOT%\extern\lib\win64\microsoft" -L..\..\lib  -lmex -lmx -lmwlapack -lmwblas -leng -DOMP -fopenmp

gcc -m64 -shared  -I..\..\win64\include -I..\.. -I"%MATLABROOT%\extern\include" -o sarnlstats_read.mexw64 -DMATLAB_MEX_FILE -Wl,--export-all-symbols %SRC% sarnlstats_read.c -L"%MATLABROOT%\bin\win64" -L"%MATLABROOT%\extern\lib\win64\microsoft" -L..\..\lib  -lmex -lmx -lmwlapack -lmwblas -leng -DOMP -fopenmp

gcc -m64 -shared  -I..\..\win64\include -I..\.. -I"%MATLABROOT%\extern\include" -o sarnlstats_write.mexw64 -DMATLAB_MEX_FILE -Wl,--export-all-symbols %SRC% sarnlstats_write.c -L"%MATLABROOT%\bin\win64" -L"%MATLABROOT%\extern\lib\win64\microsoft" -L..\..\lib  -lmex -lmx -lmwlapack -lmwblas -leng -DOMP -fopenmp

gcc -m64 -shared -I..\.. -I"%MATLABROOT%\extern\include" -o sarwrite.mexw64 -DMATLAB_MEX_FILE -Wl,--export-all-symbols %SRC% sarwrite.c -L"%MATLABROOT%\bin\win64" -L"%MATLABROOT%\extern\lib\win64\microsoft" -L..\..\lib -lmex -lmx -lmwlapack -lmwblas -leng

gcc -m64 -shared -I..\.. -I"%MATLABROOT%\extern\include" -o sarread.mexw64 -DMATLAB_MEX_FILE -Wl,--export-all-symbols %SRC% sarread.c -L"%MATLABROOT%\bin\win64" -L"%MATLABROOT%\extern\lib\win64\microsoft" -L..\..\lib -lmex -lmx -lmwlapack -lmwblas -leng

cd ..\..\win64
