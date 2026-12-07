@echo off
setlocal
"%~dp0python\python.exe" "%~dp0pipeline.py" %*
exit /b %ERRORLEVEL%
