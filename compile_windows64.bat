@echo off

CALL win64\compile_objects.bat
CALL win64\compile_lib.bat
CALL win64\compile_cli.bat
CALL win64\compile_mex.bat

md win64\build\cli 2>NUL
copy interfaces\cli\*.exe win64\build\cli
md win64\build\lib 2>NUL
copy lib\*.dll win64\build\lib
copy lib\*.a win64\build\lib
md win64\build\mex 2>NUL
copy interfaces\mex\*.m win64\build\mex
copy interfaces\mex\*.mexw64 win64\build\mex
copy interfaces\mex\*.fig win64\build\mex
