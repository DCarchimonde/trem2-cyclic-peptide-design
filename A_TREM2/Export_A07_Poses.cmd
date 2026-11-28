@echo off
setlocal
if exist "D:\anaconda\envs\cyc_a\python.exe" (
    "D:\anaconda\envs\cyc_a\python.exe" -X utf8 "%~dp0export_A07_poses.py" %*
) else (
    py -3 -X utf8 "%~dp0export_A07_poses.py" %*
)
set "export_status=%errorlevel%"
pause
exit /b %export_status%
