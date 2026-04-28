@echo off
setlocal EnableDelayedExpansion
cd /d "%~dp0"

echo.
echo ================================================================
echo   UMAT_PDALAC_CCX  --  Automatic Compilation Script (Windows)
echo   Progressive Damage Analysis for Laminated Composites
echo   CalculiX Fortran UMAT
echo ================================================================
echo.

REM ================================================================
REM USER SETTINGS  (edit these to match your installation)
REM ================================================================

REM -- Source file to compile
set SRC=UMAT_PDALAC_CCX.f90

REM -- Output object file (for static linking into ccx.exe)
set OBJ=UMAT_PDALAC_CCX.o

REM -- Output DLL name (for shared-library / LD_PRELOAD approach)
set DLL=umat_pdalac.dll

REM -- Build DLL in addition to .o ?  (set to 1 to enable)
set BUILD_DLL=1

REM -- CalculiX source directory (leave blank to skip auto-link step)
REM    Example: set CCX_SRC=C:\CalculiX\ccx_2.21\src
set CCX_SRC=

REM -- BLAS/LAPACK library paths (needed only if linking full CCX exe)
REM    Example: set BLAS_LIB=C:\CalculiX\BLAS_LAPACK\BLAS-3.11.0
set BLAS_LIB=

REM -- Output executable name (used only when CCX_SRC is set)
set CCX_EXE=ccx_pdalac.exe

REM ================================================================
REM STEP 0  --  Detect gfortran
REM ================================================================
echo [0/4] Locating gfortran ...

set GFORTRAN=

REM Check if gfortran is already in PATH
where gfortran >nul 2>&1
if %ERRORLEVEL% EQU 0 (
    set GFORTRAN=gfortran
    for /f "delims=" %%P in ('where gfortran') do (
        echo       Found in PATH: %%P
        goto :gfortran_found
    )
)

REM Search common Windows installation directories
set SEARCH_DIRS=^
    C:\msys64\mingw64\bin ^
    C:\msys64\ucrt64\bin ^
    C:\msys32\mingw32\bin ^
    C:\MinGW\bin ^
    C:\MinGW64\bin ^
    C:\TDM-GCC-64\bin ^
    C:\TDM-GCC-32\bin ^
    C:\ProgramData\chocolatey\bin ^
    "%LOCALAPPDATA%\Programs\MiKTeX\miktex\bin\x64" ^
    C:\Program Files\CodeBlocks\MinGW\bin ^
    C:\Program Files (x86)\CodeBlocks\MinGW\bin

for %%D in (%SEARCH_DIRS%) do (
    if exist "%%~D\gfortran.exe" (
        set GFORTRAN=%%~D\gfortran.exe
        echo       Found at: %%~D\gfortran.exe
        goto :gfortran_found
    )
)

echo.
echo   ERROR: gfortran.exe not found.
echo.
echo   Install one of the following, then re-run this script:
echo     - MSYS2  (recommended): https://www.msys2.org
echo       Then in MSYS2 shell:  pacman -S mingw-w64-x86_64-gcc-fortran
echo     - TDM-GCC:  https://jmeubank.github.io/tdm-gcc
echo     - MinGW-w64: https://mingw-w64.org
echo.
pause & exit /b 1

:gfortran_found

REM Print version
echo.
"%GFORTRAN%" --version 2>&1 | findstr /i "gnu\|gcc\|gfortran" || "%GFORTRAN%" --version
echo.

REM ================================================================
REM STEP 1  --  Compile UMAT object file
REM ================================================================
echo [1/4] Compiling %SRC% ...
echo.

if not exist "%SRC%" (
    echo   ERROR: Source file not found: %SRC%
    echo   Make sure you are running this script from its own folder.
    pause & exit /b 1
)

REM Release build flags
REM  -ffixed-form            : file uses fixed-form continuation (     &)
REM  -ffixed-line-length-none: remove 72-column limit
set FFLAGS=-c -O2 -ffixed-form -ffixed-line-length-none -Wall -Wno-unused-variable -Wno-surprising -Wno-unused-dummy-argument

"%GFORTRAN%" %FFLAGS% -o "%OBJ%" "%SRC%"

if %ERRORLEVEL% NEQ 0 (
    echo.
    echo   *** COMPILATION FAILED ***
    echo   Review the error messages above, fix the source, then retry.
    pause & exit /b 1
)

echo.
echo   SUCCESS:  %OBJ%  created.
echo.

REM ================================================================
REM STEP 2  --  Build shared library (.dll) for LD_PRELOAD / DLL approach
REM ================================================================
echo [2/4] Building shared library (%DLL%) ...
echo.

if "%BUILD_DLL%"=="1" (
    REM -shared        : produce a DLL
    REM -fPIC          : position-independent code (needed for shared libs)
    REM -Wl,--export-all-symbols : ensure umat_user symbol is exported
    "%GFORTRAN%" -shared -fPIC -O2 ^
        -ffixed-form -ffixed-line-length-none ^
        -Wno-unused-dummy-argument ^
        -Wl,--export-all-symbols ^
        -o "%DLL%" "%SRC%"

    if !ERRORLEVEL! NEQ 0 (
        echo   WARNING: DLL build failed. Object file is still valid.
    ) else (
        echo   SUCCESS:  %DLL%  created.
        echo.
        echo   Usage on Linux  (no CCX recompile needed):
        echo     gfortran -shared -fPIC -O2 -o libumat_pdalac.so %SRC%
        echo     LD_PRELOAD=./libumat_pdalac.so ccx -i my_model
        echo.
        echo   Usage on Windows (place DLL next to ccx.exe):
        echo     copy %DLL%  C:\path\to\ccx\
        echo     ccx.exe -i my_model
        echo     (requires ccx compiled to import umat_user dynamically)
    )
) else (
    echo   BUILD_DLL=0 -- skipping DLL build.
)
echo.

REM ================================================================
REM STEP 3  --  Optional: debug build
REM ================================================================
echo [3/4] Building debug object (with runtime checks) ...
echo.

set FFLAGS_DBG=-c -g -O0 -ffixed-form -ffixed-line-length-none ^
    -Wall -Wextra -Wno-unused-variable -Wno-unused-dummy-argument ^
    -fcheck=all -fbacktrace ^
    -ffpe-trap=invalid,overflow,zero

set OBJ_DBG=UMAT_PDALAC_CCX_debug.o

"%GFORTRAN%" %FFLAGS_DBG% -o "%OBJ_DBG%" "%SRC%" 2>&1

if %ERRORLEVEL% NEQ 0 (
    echo   WARNING: Debug build failed (non-fatal, release object is fine).
) else (
    echo   SUCCESS:  %OBJ_DBG%  created  (use this for debugging runs).
)
echo.

REM ================================================================
REM STEP 3  --  Optional: link full CalculiX executable
REM ================================================================
echo [4/4] Linking with CalculiX ...
echo.

if "%CCX_SRC%"=="" (
    echo   CCX_SRC not set -- skipping auto-link.
    echo   To link manually, set CCX_SRC at the top of this script.
    echo   See HOW-TO section below for details.
    goto :show_howto
)

if not exist "%CCX_SRC%" (
    echo   WARNING: CCX_SRC directory not found: %CCX_SRC%
    echo   Skipping link step.
    goto :show_howto
)

echo   Collecting CalculiX object files from: %CCX_SRC%
echo.

REM Replace umat.o with our UMAT object so symbols resolve correctly
REM (CalculiX's default umat.f contains a stub umat_user; we override it)
set CCX_OBJECTS=
for %%F in ("%CCX_SRC%\*.o") do (
    if /i not "%%~nF"=="umat" (
        set CCX_OBJECTS=!CCX_OBJECTS! "%%F"
    )
)

set LINK_FLAGS=-O2 -static
set LIBS=
if not "%BLAS_LIB%"=="" set LIBS=-L"%BLAS_LIB%" -lblas -llapack

echo   Linking %CCX_EXE% ...
"%GFORTRAN%" %LINK_FLAGS% -o "%CCX_EXE%" "%OBJ%" %CCX_OBJECTS% %LIBS% -lpthread

if %ERRORLEVEL% NEQ 0 (
    echo.
    echo   *** LINK FAILED ***
    echo   Common causes:
    echo     - BLAS/LAPACK not found: set BLAS_LIB in this script.
    echo     - CalculiX objects not compiled yet: compile CCX source first.
    echo     - Symbol conflict: ensure umat.o is excluded (see script logic).
    pause & exit /b 1
)

echo.
echo   SUCCESS:  %CCX_EXE%  created.
echo.

:show_howto
echo ================================================================
echo   HOW TO INTEGRATE UMAT_PDALAC_CCX WITH CALCULIX
echo ================================================================
echo.
echo   ---- METHOD A: Replace umat_user stub in CalculiX source ----
echo   (Recommended -- no Makefile editing needed)
echo.
echo   1. Download CalculiX source from http://www.dhondt.de
echo      e.g.  ccx_2.21.src.tar.bz2
echo   2. Open:  [ccx_src]\umat.f
echo      Find the stub subroutine  umat_user(...)  near the bottom.
echo   3. Delete the stub body and paste the content of
echo      UMAT_PDALAC_CCX.f90 in its place (keep the END SUBROUTINE).
echo   4. Recompile CalculiX:
echo        make  (Linux/MSYS2)
echo        or use the provided Makefile on Windows.
echo.
echo   ---- METHOD B: Object-file override during link ---------------
echo   (Requires access to all CCX .o files)
echo.
echo   Set CCX_SRC at the top of this script to your ccx src folder,
echo   then re-run.  This script will link everything automatically,
echo   excluding the original umat.o to avoid symbol conflicts.
echo.
echo   ---- METHOD C: Use with PrePoMax / FreeCAD-FEM ---------------
echo   PrePoMax and FreeCAD-FEM call the system ccx binary.
echo   Build a custom ccx.exe using Method A or B, then point
echo   PrePoMax to that custom binary in its settings.
echo.
echo ================================================================
echo   CalculiX INPUT FILE KEYWORDS (paste into your .inp model)
echo ================================================================
echo.
echo   *MATERIAL, NAME=PDALAC_COMPOSITE
echo   *USER MATERIAL, CONSTANTS=58
echo   E11,  E22,  E33,  ANU12, ANU13, ANU23, G12,  G13,
echo   G23,  Xt,   Xc,   Yt,   Yc,   Zt,   Zc,   S12,
echo   S13,  S23,  EpsXt,EpsXc,EpsYt,EpsYc,EpsZt,EpsZc,
echo   GamS12,GamS13,GamS23,failure_id,damage_id,beta_ft,beta_fc,
echo   beta_mt,beta_mc,beta_s,a_ft,n_ft,a_fc,n_fc,a_mt,
echo   n_mt,a_mc,n_mc,a_s,n_s,G_ft,G_fc,G_mt,G_mc,G_IC,
echo   G_IIC,le,let,alpha,beta_cdm,THETAF,MGF,E11F,ANU12F
echo   *DEPVAR
echo   14
echo.
echo   failure_id:  1=MaxStress 2=MaxStrain 3=TsaiWu 4=Hoffman
echo                5=Hashin    6=HashinRotem  7=Puck
echo   damage_id:   1=Instant   2=Recursive  3=Exponential
echo                4=ConstStress  5=CDM-CrackBand
echo.
echo ================================================================
echo.
pause
endlocal
