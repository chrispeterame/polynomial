@echo off
chcp 65001 >nul
title 多项式求根工具 - 服务启动器

echo ========================================
echo   多项式求根工具 - 服务启动器
echo ========================================
echo.

set PYTHON_CMD=
set PIP_CMD=

echo [步骤 1/5] 检测Python环境...
echo.

REM 尝试多种方式找到Python
where python >nul 2>&1
if %errorlevel%==0 (
    set PYTHON_CMD=python
    echo [OK] 找到 python 命令
    goto :found_python
)

where python3 >nul 2>&1
if %errorlevel%==0 (
    set PYTHON_CMD=python3
    echo [OK] 找到 python3 命令
    goto :found_python
)

where py >nul 2>&1
if %errorlevel%==0 (
    set PYTHON_CMD=py
    echo [OK] 找到 py 命令
    goto :found_python
)

REM 检查常见的Python安装路径
if exist "C:\Python39\python.exe" (
    set PYTHON_CMD=C:\Python39\python.exe
    echo [OK] 在 C:\Python39 找到Python
    goto :found_python
)

if exist "C:\Python310\python.exe" (
    set PYTHON_CMD=C:\Python310\python.exe
    echo [OK] 在 C:\Python310 找到Python
    goto :found_python
)

if exist "C:\Python311\python.exe" (
    set PYTHON_CMD=C:\Python311\python.exe
    echo [OK] 在 C:\Python311 找到Python
    goto :found_python
)

if exist "C:\Python312\python.exe" (
    set PYTHON_CMD=C:\Python312\python.exe
    echo [OK] 在 C:\Python312 找到Python
    goto :found_python
)

REM 检查用户目录下的Python
if exist "%LOCALAPPDATA%\Programs\Python\Python39\python.exe" (
    set PYTHON_CMD=%LOCALAPPDATA%\Programs\Python\Python39\python.exe
    echo [OK] 在用户目录找到 Python39
    goto :found_python
)

if exist "%LOCALAPPDATA%\Programs\Python\Python310\python.exe" (
    set PYTHON_CMD=%LOCALAPPDATA%\Programs\Python\Python310\python.exe
    echo [OK] 在用户目录找到 Python310
    goto :found_python
)

if exist "%LOCALAPPDATA%\Programs\Python\Python311\python.exe" (
    set PYTHON_CMD=%LOCALAPPDATA%\Programs\Python\Python311\python.exe
    echo [OK] 在用户目录找到 Python311
    goto :found_python
)

if exist "%LOCALAPPDATA%\Programs\Python\Python312\python.exe" (
    set PYTHON_CMD=%LOCALAPPDATA%\Programs\Python\Python312\python.exe
    echo [OK] 在用户目录找到 Python312
    goto :found_python
)

goto :no_python

:found_python
echo.
echo [信息] 使用的Python命令: %PYTHON_CMD%
echo.

REM 显示Python版本
%PYTHON_CMD% --version
echo.

REM 尝试使用 python -m pip (最可靠的方式)
set PIP_CMD=%PYTHON_CMD% -m pip

echo [步骤 2/5] 检查pip是否可用...
%PIP_CMD% --version >nul 2>&1
if %errorlevel%==0 (
    echo [OK] pip 可用 (%PIP_CMD%)
    goto :install_deps
)

echo [警告] pip 不可用，尝试其他方式...
goto :pip_error

:install_deps
echo.
echo [步骤 3/5] 安装依赖包...
echo.

echo 正在安装 flask...
%PIP_CMD% install flask --quiet
if %errorlevel%==0 (
    echo [OK] flask 安装成功
) else (
    echo [警告] flask 安装可能有问题
)

echo 正在安装 flask-cors...
%PIP_CMD% install flask-cors --quiet
if %errorlevel%==0 (
    echo [OK] flask-cors 安装成功
) else (
    echo [警告] flask-cors 安装可能有问题
)

echo.
echo [步骤 4/5] 验证依赖安装...
%PYTHON_CMD% -c "import flask; import flask_cors; print('所有依赖导入成功！')" >nul 2>&1
if %errorlevel%==0 (
    echo [OK] 所有依赖验证通过
) else (
    echo [警告] 依赖验证失败，但仍尝试启动服务器...
)

goto :start_server

:start_server
echo.
echo [步骤 5/5] 启动Flask服务器...
echo.
echo ========================================
echo   ✅ 服务器准备就绪！
echo ========================================
echo.
echo   请在浏览器中访问以下地址：
echo.
echo   👉  http://localhost:5000
echo.
echo ========================================
echo   按 Ctrl+C 可以停止服务器
echo ========================================
echo.

%PYTHON_CMD% app.py

goto :end

:no_python
echo.
echo ========================================
echo   ❌ 错误：未检测到Python环境
echo ========================================
echo.
echo 可能的原因：
echo   1. Python未安装
echo   2. Python未添加到系统PATH
echo   3. Python安装路径不标准
echo.
echo 解决方案：
echo.
echo 方法1：安装Python（推荐）
echo   - 访问 https://www.python.org/downloads/
echo   - 下载并安装最新版本的Python
echo   - ⚠️  重要：安装时勾选 "Add Python to PATH"
echo.
echo 方法2：手动添加Python到PATH
echo   - 找到Python安装目录（通常在 C:\Python3x 或用户目录）
echo   - 将以下路径添加到系统环境变量PATH：
echo     * Python安装目录（如 C:\Python311）
echo     * Python安装目录下的Scripts文件夹（如 C:\Python311\Scripts）
echo.
echo 方法3：使用已安装的Python
echo   如果您确定已安装Python，请尝试：
echo   - 打开"开始菜单" ^> "Python" ^> "Python (command line)"
echo   - 或者在文件资源管理器中找到python.exe，双击打开
echo.
pause
exit /b 1

:pip_error
echo.
echo ========================================
echo   ⚠️  警告：pip不可用
echo ========================================
echo.
echo 虽然检测到了Python，但pip命令不可用。
echo.
echo 可能的原因：
echo   1. Python安装不完整
echo   2. Scripts目录未添加到PATH
echo.
echo 尝试手动修复：
echo.
echo 方法1：重新安装Python
echo   - 卸载当前Python
echo   - 重新安装，并确保勾选 "Add Python to PATH"
echo.
echo 方法2：尝试直接启动服务器
echo   如果之前已经安装过依赖，可以直接启动：
echo.

choice /c YN /m "是否尝试直接启动服务器？"
if errorlevel 2 goto :end
if errorlevel 1 goto :start_server

goto :end

:end
echo.
echo 程序结束。
pause
