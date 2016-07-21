@echo off

CALL compile_objects.bat
CALL compile_lib.bat
CALL compile_cli.bat
CALL compile_mex.bat
CALL pack.bat

