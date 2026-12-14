@echo off
setlocal DisableDelayedExpansion
if not exist "%~dp0python\python.exe" goto incomplete
if not exist "%~dp0pipeline.py" goto incomplete
if "%~1"=="" goto help
"%~dp0python\python.exe" "%~dp0pipeline.py" %*
exit /b %ERRORLEVEL%

:help
"%~dp0python\python.exe" "%~dp0pipeline.py" --help
exit /b %ERRORLEVEL%

:incomplete
if not exist "%~dp0python\python.exe" echo Fichier manquant : "%~dp0python\python.exe" 1>&2
if not exist "%~dp0pipeline.py" echo Fichier manquant : "%~dp0pipeline.py" 1>&2
echo Le dossier VEP-rust-local-main contient les sources. 1>&2
echo Telechargez le kit Windows complet puis extrayez tout le ZIP dans un nouveau dossier. 1>&2
echo https://github.com/martbro/VEP-rust-local/releases/latest/download/VEP-rust-local-Windows-x64.zip 1>&2
echo Ouvrez PowerShell dans ce dossier et lancez .\vep-local.cmd --help 1>&2
exit /b 2
