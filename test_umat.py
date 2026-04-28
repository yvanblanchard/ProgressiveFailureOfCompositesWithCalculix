"""
test_umat.py - Test harness for UMAT_PDALAC_CCX shared library.

Two modes:

  --mode direct   (default)
        Load umat_pdalac.dll via ctypes and call umat_user_ in-process,
        ramping a single Voigt strain component over N increments.
        State variables are carried forward between increments so damage
        evolution can be observed.  No CalculiX dependency.

  --mode ccx
        Generate a single-element C3D8 unit-cube INP file, copy the DLL
        as 'libumat_pdalac.dll' (CalculiX prepends 'lib' to the library
        name parsed from the @-material-name), and run ccx_dynamic.exe.
        Requires that ccx_dynamic.exe was compiled with
        CALCULIX_EXTERNAL_BEHAVIOURS_SUPPORT.  If it was not, the @-name
        is parsed as a regular ABAQUS material name and the run will
        fail with "no UMAT subroutine for user material" or similar.

Function signature exactly mirrors call_external_umat_user.c (30 args
plus the hidden trailing string-length argument that gfortran appends
when a CHARACTER*80 dummy is present).
"""

import argparse
import ctypes
import os
import shutil
import subprocess
import sys
from ctypes import c_char_p, c_int, c_double, POINTER, byref
from pathlib import Path


# ---------------------------------------------------------------------------
# Defaults
# ---------------------------------------------------------------------------

# 58 *USER MATERIAL constants in the order read by UMAT_PDALAC_CCX.f90.
# Generic CFRP-like values just so the routine has finite, valid inputs.
DEFAULT_MATERIAL = [
    # 1-9   elastic constants
    150000.0,  9000.0,  9000.0,           # E11, E22, E33     (MPa)
    0.32,    0.32,    0.40,               # nu12, nu13, nu23
    4500.0,  4500.0,  3200.0,             # G12, G13, G23     (MPa)
    # 10-18 strengths
    2500.0, 1500.0,                       # Xt, Xc
    50.0,   250.0,                        # Yt, Yc
    50.0,   250.0,                        # Zt, Zc
    100.0,  100.0,  50.0,                 # S12, S13, S23
    # 19-27 strain allowables
    0.01670, 0.01000,                     # EpsXt, EpsXc
    0.00556, 0.02780,                     # EpsYt, EpsYc
    0.00556, 0.02780,                     # EpsZt, EpsZc
    0.02220, 0.02220, 0.01560,            # GamS12, GamS13, GamS23
    # 28-29 IDs
    1.0,                                  # failure_id (1=MaxStress)
    1.0,                                  # damage_id  (1=Instant)
    # 30-34 beta_*
    0.99, 0.99, 0.99, 0.99, 0.99,
    # 35-44 a_*, n_*
    1.0, 1.0,  1.0, 1.0,  1.0, 1.0,  1.0, 1.0,  1.0, 1.0,
    # 45-50 G_*, G_IC, G_IIC
    100.0, 80.0, 1.0, 1.5, 0.5, 1.0,
    # 51-54 le, let, alpha, beta_cdm
    1.0, 1.0, 1.0, 1.0,
    # 55-58 Puck-only
    0.95, 0.5, 230000.0, 0.20,
]
assert len(DEFAULT_MATERIAL) == 58

NSTATEV = 14   # *DEPVAR (the 14th slot is the init flag)
MI      = 8    # max integration points per element (C3D8 has 8)

VOIGT_LABELS = ["e11", "e22", "e33", "g12", "g13", "g23"]


# ---------------------------------------------------------------------------
# DLL loading
# ---------------------------------------------------------------------------

def find_dll(explicit):
    if explicit:
        p = Path(explicit).resolve()
    else:
        here = Path(__file__).resolve().parent
        for name in ("umat_pdalac.dll", "libumat_pdalac.dll"):
            cand = here / name
            if cand.exists():
                return cand
        sys.exit(
            "Could not locate umat_pdalac.dll next to test_umat.py. "
            "Pass --dll explicitly."
        )
    if not p.exists():
        sys.exit(f"--dll path does not exist: {p}")
    return p


_GFORTRAN_RUNTIME_DLLS = (
    "libgfortran-5.dll",
    "libquadmath-0.dll",
    "libwinpthread-1.dll",
    "libgcc_s_seh-1.dll",
)

# Likely locations of the gfortran runtime on Windows (MSYS2 / TDM-GCC / MinGW).
_GFORTRAN_DEFAULT_PATHS = (
    r"C:\msys64\ucrt64\bin",
    r"C:\msys64\mingw64\bin",
    r"C:\msys32\mingw32\bin",
    r"C:\TDM-GCC-64\bin",
    r"C:\MinGW64\bin",
    r"C:\MinGW\bin",
)


def add_gfortran_runtime_to_search_path(extra=None):
    """Call os.add_dll_directory() for any folder that holds the gfortran
    runtime DLLs, so ctypes.CDLL can resolve them when loading the UMAT DLL.
    Silently ignores folders that do not exist (or do not contain the DLLs).
    """
    candidates = []
    if extra:
        candidates.append(extra)
    candidates.extend(_GFORTRAN_DEFAULT_PATHS)

    added = []
    for c in candidates:
        p = Path(c)
        if not p.is_dir():
            continue
        if not any((p / d).exists() for d in _GFORTRAN_RUNTIME_DLLS):
            continue
        try:
            os.add_dll_directory(str(p))
            added.append(str(p))
        except (OSError, AttributeError):
            pass
    return added


def load_umat(dll_path, runtime_dir=None):
    """Load the DLL and bind umat_user_ with the full 31-arg signature.

    Layout follows call_external_umat_user.c (30 visible args) plus the
    trailing int string-length that gfortran appends for the CHARACTER*80
    dummy 'amat'.
    """
    added = add_gfortran_runtime_to_search_path(runtime_dir)
    if added:
        print(f"[direct] gfortran runtime path(s): {', '.join(added)}")
    try:
        lib = ctypes.CDLL(str(dll_path))
    except OSError as exc:
        sys.exit(
            f"Failed to load {dll_path}: {exc}\n"
            f"This usually means a gfortran runtime DLL "
            f"({', '.join(_GFORTRAN_RUNTIME_DLLS)}) is missing.\n"
            f"Either pass --runtime <dir> pointing to the folder that "
            f"contains them, or copy them next to umat_pdalac.dll."
        )
    # gfortran default name-mangling: lower-case + trailing underscore.
    fn = getattr(lib, "umat_user_", None) or getattr(lib, "umat_user")
    fn.restype = None
    fn.argtypes = [
        c_char_p,            #  1 amat
        POINTER(c_int),      #  2 iel
        POINTER(c_int),      #  3 iint
        POINTER(c_int),      #  4 kode
        POINTER(c_double),   #  5 elconloc(58)
        POINTER(c_double),   #  6 emec(6)
        POINTER(c_double),   #  7 emec0(6)
        POINTER(c_double),   #  8 beta(6)
        POINTER(c_double),   #  9 xokl(3,3)
        POINTER(c_double),   # 10 voj
        POINTER(c_double),   # 11 xkl(3,3)
        POINTER(c_double),   # 12 vj
        POINTER(c_int),      # 13 ithermal
        POINTER(c_double),   # 14 t1l
        POINTER(c_double),   # 15 dtime
        POINTER(c_double),   # 16 time
        POINTER(c_double),   # 17 ttime
        POINTER(c_int),      # 18 icmd
        POINTER(c_int),      # 19 ielas
        POINTER(c_int),      # 20 mi
        POINTER(c_int),      # 21 nstate_
        POINTER(c_double),   # 22 xstateini(nstate_, mi, *)
        POINTER(c_double),   # 23 xstate    (nstate_, mi, *)
        POINTER(c_double),   # 24 stre(6)
        POINTER(c_double),   # 25 stiff(21)
        POINTER(c_int),      # 26 iorien
        POINTER(c_double),   # 27 pgauss(3)
        POINTER(c_double),   # 28 orab(7,*)
        POINTER(c_double),   # 29 pnewdt
        POINTER(c_int),      # 30 ipkon
        c_int,               # 31 hidden trailing string-length
    ]
    return fn


# ---------------------------------------------------------------------------
# Direct ctypes test
# ---------------------------------------------------------------------------

def run_direct(args):
    dll = find_dll(args.dll)
    print(f"[direct] DLL: {dll}")
    umat = load_umat(dll, runtime_dir=args.runtime)

    if args.axis < 0 or args.axis > 5:
        sys.exit("--axis must be in 0..5")

    print(f"[direct] Loading axis {args.axis} ({VOIGT_LABELS[args.axis]}), "
          f"eps_final={args.eps:g}, steps={args.steps}\n")

    # Persistent material constants and state arrays
    props      = (c_double * 58)(*args.material)
    xstateini  = (c_double * (NSTATEV * MI))(*([0.0] * (NSTATEV * MI)))
    xstate     = (c_double * (NSTATEV * MI))(*([0.0] * (NSTATEV * MI)))

    # Fixed-shape arguments reused across increments
    beta_arr = (c_double * 6)(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    F_id     = (c_double * 9)(1, 0, 0,  0, 1, 0,  0, 0, 1)  # identity 3x3
    pgauss   = (c_double * 3)(0.0, 0.0, 0.0)
    orab     = (c_double * 7)(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    amat_buf = b"PDALAC".ljust(80, b" ")

    iel      = c_int(1)
    iint     = c_int(1)
    kode     = c_int(-100)   # any negative integer; UMAT_PDALAC_CCX ignores it
    ithermal = c_int(0)
    icmd     = c_int(0)
    ielas    = c_int(0)
    mi_v     = c_int(MI)
    nstate_v = c_int(NSTATEV)
    iorien   = c_int(0)
    ipkon    = c_int(0)
    voj      = c_double(1.0)
    vj       = c_double(1.0)
    t1l      = c_double(20.0)

    # Header
    hdr = (f"{'inc':>4} {'time':>8} {'eps_'+VOIGT_LABELS[args.axis]:>12} "
           f"{'sig_11':>12} {'sig_22':>12} {'sig_33':>12} "
           f"{'sig_12':>12} {'sig_13':>12} {'sig_23':>12} "
           f"{'min(dmg)':>10} {'max(e)':>10}")
    print(hdr)
    print("-" * len(hdr))

    last_stress = None
    last_stiff  = None

    for k in range(1, args.steps + 1):
        t0 = (k - 1) / args.steps
        t1 = k / args.steps

        emec_vals  = [0.0] * 6
        emec0_vals = [0.0] * 6
        emec_vals[args.axis]  = t1 * args.eps
        emec0_vals[args.axis] = t0 * args.eps

        emec   = (c_double * 6)(*emec_vals)
        emec0  = (c_double * 6)(*emec0_vals)
        stre   = (c_double * 6)(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
        stiff  = (c_double * 21)(*([0.0] * 21))
        dtime  = c_double(t1 - t0)
        time   = c_double(t1)
        ttime  = c_double(t1)
        pnewdt = c_double(1.0)

        # carry state forward
        for i in range(NSTATEV * MI):
            xstateini[i] = xstate[i]

        umat(
            amat_buf,
            byref(iel), byref(iint), byref(kode),
            props,
            emec, emec0, beta_arr,
            F_id, byref(voj), F_id, byref(vj),
            byref(ithermal), byref(t1l),
            byref(dtime), byref(time), byref(ttime),
            byref(icmd), byref(ielas),
            byref(mi_v), byref(nstate_v),
            xstateini, xstate,
            stre, stiff,
            byref(iorien), pgauss, orab,
            byref(pnewdt),
            byref(ipkon),
            len(amat_buf),                       # hidden string length
        )

        dmg_min = min(xstate[0], xstate[1], xstate[2],
                      xstate[3], xstate[4], xstate[5])
        # SDVs 7-12 are the failure flags; we approximate "max e" via the
        # ratio of stress to nominal allowable on the loaded axis.
        # (UMAT does not export e; we just print the smallest damage and
        # the load axis component.)
        print(f"{k:>4} {t1:>8.4f} {emec_vals[args.axis]:>12.6f} "
              f"{stre[0]:>12.4e} {stre[1]:>12.4e} {stre[2]:>12.4e} "
              f"{stre[3]:>12.4e} {stre[4]:>12.4e} {stre[5]:>12.4e} "
              f"{dmg_min:>10.4f} {'-':>10}")

        last_stress = list(stre)
        last_stiff  = list(stiff)

    # Final state dump
    print("\n[direct] Final SDVs (xstate at iint=1, iel=1):")
    sdv_labels = [
        "dmg(1)  fiber",
        "dmg(2)  matrix-y",
        "dmg(3)  matrix-z",
        "dmg(4)  shear-12",
        "dmg(5)  shear-13",
        "dmg(6)  shear-23",
        "fflag(1) fiber",
        "fflag(2) matrix-y",
        "fflag(3) matrix-z",
        "fflag(4) shear-12",
        "fflag(5) shear-13",
        "fflag(6) shear-23",
        "Del_Stat",
        "init_flag",
    ]
    for i, lab in enumerate(sdv_labels):
        print(f"  SDV{i+1:2d}  {lab:<22s} = {xstate[i]:>14.6e}")

    # Tangent at last increment - upper-triangular Voigt vector
    print("\n[direct] Final tangent stiff(21) [upper-triangular column-major]:")
    # Print as a 6x6 matrix for readability
    C = [[0.0]*6 for _ in range(6)]
    # k = j*(j-1)/2 + i, with i<=j, 1-indexed.  Re-expand:
    k = 0
    for j in range(6):
        for i in range(j + 1):
            C[i][j] = last_stiff[k]
            C[j][i] = last_stiff[k]
            k += 1
    for row in C:
        print("  " + "  ".join(f"{v:>12.4e}" for v in row))

    # Quick sanity check for elastic case (no damage triggered)
    if abs(args.eps) < 0.005:
        e_axis = args.eps
        s_axis = last_stress[args.axis]
        if abs(e_axis) > 1e-12:
            print(f"\n[direct] sigma/eps on axis {args.axis} "
                  f"= {s_axis/e_axis:.4e}  (compare with stiff[axis,axis])")


# ---------------------------------------------------------------------------
# CalculiX integration test
# ---------------------------------------------------------------------------

INP_TEMPLATE_HEADER = """\
** UMAT_PDALAC_CCX single-element test (auto-generated)
*NODE, NSET=ALL
1, 0.0, 0.0, 0.0
2, 1.0, 0.0, 0.0
3, 1.0, 1.0, 0.0
4, 0.0, 1.0, 0.0
5, 0.0, 0.0, 1.0
6, 1.0, 0.0, 1.0
7, 1.0, 1.0, 1.0
8, 0.0, 1.0, 1.0
*ELEMENT, TYPE=C3D8, ELSET=CUBE
1, 1, 2, 3, 4, 5, 6, 7, 8
"""


def write_inp(path, props, eps, axis, steps, mat_name):
    if axis not in (0, 1, 2):
        sys.exit("--mode ccx currently supports --axis 0/1/2 only "
                 "(uniaxial normal strain).")

    lines = [INP_TEMPLATE_HEADER.rstrip()]
    lines.append(f"*MATERIAL, NAME={mat_name}")
    lines.append("*USER MATERIAL, CONSTANTS=58")
    for i in range(0, 58, 8):
        chunk = props[i:i + 8]
        lines.append(", ".join(f"{p:.6e}" for p in chunk))
    lines.append("*DEPVAR")
    lines.append(f"{NSTATEV}")
    lines.append(f"*SOLID SECTION, ELSET=CUBE, MATERIAL={mat_name}")

    # Symmetry-style fixities so the cube can stretch freely on each axis
    lines.append("*BOUNDARY")
    for n in (1, 4, 5, 8):
        lines.append(f"{n}, 1, 1, 0.0")
    for n in (1, 2, 5, 6):
        lines.append(f"{n}, 2, 2, 0.0")
    for n in (1, 2, 3, 4):
        lines.append(f"{n}, 3, 3, 0.0")

    # Step
    dt = 1.0 / steps
    lines.append(f"*STEP, NLGEOM=NO, INC={steps + 50}")
    lines.append("*STATIC")
    lines.append(f"{dt}, 1.0, {dt/100.0}, {dt}")
    lines.append("*BOUNDARY")
    if axis == 0:
        nodes = (2, 3, 6, 7)
        dof = 1
    elif axis == 1:
        nodes = (3, 4, 7, 8)
        dof = 2
    else:
        nodes = (5, 6, 7, 8)
        dof = 3
    for n in nodes:
        lines.append(f"{n}, {dof}, {dof}, {eps:.6f}")

    lines.append("*EL PRINT, ELSET=CUBE")
    lines.append("S, E, SDV")
    lines.append("*NODE FILE")
    lines.append("U")
    lines.append("*EL FILE")
    lines.append("S, E")
    lines.append("*END STEP")

    path.write_text("\n".join(lines) + "\n")


# --------------------------------------------------------------------------
# Shim: small Fortran wrapper that adds a `subroutine umat(...)` forwarding
# into umat_user(...).  Gfortran emits this as the symbol `umat_`, which is
# what CalculiX's external-behaviour parser dlsym's when the material name
# contains no underscore (i.e. '@LIBRARY' form).  See external.c line 263:
# treatExternalBehaviour(n, i, l, "umat_").
# --------------------------------------------------------------------------
SHIM_FORTRAN = r"""!
! Auto-generated by test_umat.py - DO NOT EDIT
! Wraps umat_user(...) so the library exposes a `umat_` symbol that
! CalculiX's external-behaviour loader can pick up via the
! '@LIBNAME' (no-underscore) material-name form.
!
      subroutine umat(amat,iel,iint,kode,elconloc,emec,emec0,
     &    beta,xokl,voj,xkl,vj,ithermal,t1l,dtime,time,ttime,
     &    icmd,ielas,mi,nstate_,xstateini,xstate,stre,stiff,
     &    iorien,pgauss,orab,pnewdt,ipkon)
      implicit none
      character*80 amat
      integer iel,iint,kode,ithermal,icmd,ielas,mi,nstate_
      integer ipkon,iorien
      double precision elconloc(*),emec(6),emec0(6),beta(6)
      double precision xokl(3,3),voj,xkl(3,3),vj
      double precision t1l,dtime,time,ttime,pnewdt
      double precision xstateini(*),xstate(*)
      double precision stre(6),stiff(21)
      double precision pgauss(3),orab(*)
      external umat_user
      call umat_user(amat,iel,iint,kode,elconloc,emec,emec0,
     &    beta,xokl,voj,xkl,vj,ithermal,t1l,dtime,time,ttime,
     &    icmd,ielas,mi,nstate_,xstateini,xstate,stre,stiff,
     &    iorien,pgauss,orab,pnewdt,ipkon)
      return
      end subroutine
"""


def find_gfortran():
    """Return path to gfortran.exe, or None."""
    p = shutil.which("gfortran")
    if p:
        return Path(p)
    for d in _GFORTRAN_DEFAULT_PATHS:
        cand = Path(d) / "gfortran.exe"
        if cand.exists():
            return cand
    return None


def build_shim_dll(src_f90, workdir, dll_name="libumatpdalac.dll"):
    """Compile {src_f90 + shim} into a single DLL exposing both umat_user_
    and umat_ symbols.  Returns the path to the built DLL or None on failure.
    """
    gf = find_gfortran()
    if gf is None:
        print("[ccx] gfortran not found; skipping shim build.")
        return None

    shim_f = workdir / "umat_shim.f"
    shim_f.write_text(SHIM_FORTRAN)

    out_dll = workdir / dll_name
    cmd = [
        str(gf), "-shared", "-fPIC", "-O2",
        "-ffixed-form", "-ffixed-line-length-none",
        "-Wno-unused-dummy-argument",
        "-Wl,--export-all-symbols",
        "-o", str(out_dll),
        str(src_f90), str(shim_f),
    ]
    print(f"[ccx] Building shim DLL with: {gf}")
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    except subprocess.TimeoutExpired:
        print("[ccx] gfortran compile TIMEOUT")
        return None
    if r.returncode != 0:
        print("[ccx] gfortran compile FAILED:")
        print(r.stdout)
        print(r.stderr)
        return None
    print(f"[ccx] Built: {out_dll}")
    return out_dll


def run_ccx(args):
    ccx = Path(args.ccx).resolve()
    if not ccx.exists():
        sys.exit(f"ccx_dynamic.exe not found: {ccx}")

    workdir = Path(args.workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)

    # Strategy:
    #  - Material name '@UMATPDALAC' (no underscore in lib name) so the
    #    parser yields library='UMATPDALAC', function='umat_' (literal,
    #    lowercase, hardcoded in CalculiX external.c).
    #  - Library file on disk: libumatpdalac.dll  (Win FS is case-insensitive,
    #    so libUMATPDALAC.dll resolves the same).
    #  - Build a shim DLL (umat -> umat_user) so 'umat_' resolves.
    here = Path(__file__).resolve().parent
    src_f90 = here / "UMAT_PDALAC_CCX.f90"
    target_dll = workdir / "libumatpdalac.dll"
    mat_name = "@UMATPDALAC"

    if args.no_shim:
        # User opted out: just copy the existing DLL.  Will likely fail
        # because it does not export `umat_`, only `umat_user_`.
        dll = find_dll(args.dll)
        shutil.copy2(dll, target_dll)
        print(f"[ccx] DLL copied to: {target_dll} (no shim)")
    else:
        if not src_f90.exists():
            sys.exit(f"Source file not found: {src_f90}\n"
                     f"--mode ccx (default) expects UMAT_PDALAC_CCX.f90 next "
                     f"to test_umat.py so it can build a shim DLL with the "
                     f"alias symbol.  Pass --no-shim to skip and copy the "
                     f"existing DLL as-is.")
        built = build_shim_dll(src_f90, workdir, dll_name="libumatpdalac.dll")
        if built is None:
            sys.exit("[ccx] shim DLL build failed - cannot proceed.  Pass "
                     "--no-shim to skip the rebuild, or install gfortran.")

    # ccx_dynamic.exe may use LOAD_LIBRARY_SEARCH_* flags that exclude PATH.
    # Copy the gfortran runtime DLLs next to the UMAT DLL so dependency
    # resolution succeeds via the loading-DLL's directory + CWD.
    runtime_src = None
    for c in ((args.runtime,) if args.runtime else ()) + _GFORTRAN_DEFAULT_PATHS:
        if c and Path(c).is_dir() and all((Path(c)/d).exists()
                                          for d in _GFORTRAN_RUNTIME_DLLS):
            runtime_src = Path(c)
            break
    if runtime_src is not None:
        for d in _GFORTRAN_RUNTIME_DLLS:
            shutil.copy2(runtime_src / d, workdir / d)
        print(f"[ccx] gfortran runtime copied from: {runtime_src}")
    else:
        print("[ccx] WARNING: gfortran runtime DLLs not found; ccx may fail "
              "to load the UMAT DLL.")

    inp_path = workdir / "test_umat.inp"
    write_inp(inp_path, args.material, args.eps, args.axis, args.steps,
              mat_name=mat_name)
    print(f"[ccx] INP written  : {inp_path}")
    print(f"[ccx] Material name: {mat_name}")

    # ccx_dynamic.exe needs MKL / iomp DLLs from its own folder; the UMAT
    # DLL needs the gfortran runtime.  Put both on PATH; CWD is workdir
    # so libumat_pdalac.dll resolves first when ccx LoadLibrary's it.
    env = os.environ.copy()
    extra_paths = [str(ccx.parent)]
    for c in ((args.runtime,) if args.runtime else ()) + _GFORTRAN_DEFAULT_PATHS:
        if c and Path(c).is_dir() and any((Path(c)/d).exists()
                                          for d in _GFORTRAN_RUNTIME_DLLS):
            extra_paths.append(c)
            break
    env["PATH"] = os.pathsep.join(extra_paths) + os.pathsep + env.get("PATH", "")
    env["OMP_NUM_THREADS"] = env.get("OMP_NUM_THREADS", "1")
    print(f"[ccx] PATH prefix  : {os.pathsep.join(extra_paths)}")

    cmd = [str(ccx), "-i", "test_umat"]
    print(f"[ccx] Running      : {' '.join(cmd)}")
    print(f"[ccx] cwd          : {workdir}")
    print()

    try:
        r = subprocess.run(cmd, cwd=str(workdir), env=env,
                           capture_output=True, text=True, timeout=180)
    except subprocess.TimeoutExpired:
        sys.exit("[ccx] TIMEOUT after 180 s")
    except FileNotFoundError as exc:
        sys.exit(f"[ccx] failed to launch: {exc}")

    print("================ ccx stdout ================")
    print(r.stdout)
    if r.stderr.strip():
        print("================ ccx stderr ================")
        print(r.stderr)
    print(f"[ccx] exit code = {r.returncode}")

    dat = workdir / "test_umat.dat"
    if dat.exists():
        print(f"\n================ {dat.name} ================")
        print(dat.read_text())
    else:
        print(f"\n[ccx] No .dat file produced; check stdout for errors.")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_args():
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--mode", choices=("direct", "ccx"), default="direct",
                    help="direct = ctypes call into DLL; "
                         "ccx = ccx_dynamic.exe + 1-element INP.")
    ap.add_argument("--dll", default=None,
                    help="Path to umat_pdalac.dll (default: next to script)")
    ap.add_argument("--ccx",
                    default=r"C:\YVAN\PrePoMax v2.3.5 dev\Solver\ccx_dynamic.exe",
                    help="Path to ccx_dynamic.exe (mode=ccx only)")
    ap.add_argument("--workdir", default=str(here / "ccx_test_run"),
                    help="Working directory for mode=ccx")
    ap.add_argument("--axis", type=int, default=1,
                    help="Voigt axis to load: "
                         "0=11, 1=22, 2=33, 3=12, 4=13, 5=23  "
                         "(direct only; ccx supports 0/1/2)")
    ap.add_argument("--eps", type=float, default=0.005,
                    help="Final strain magnitude on the chosen axis")
    ap.add_argument("--steps", type=int, default=20,
                    help="Number of equal increments")
    ap.add_argument("--material", type=float, nargs=58,
                    default=DEFAULT_MATERIAL,
                    metavar="P",
                    help="Override the 58 *USER MATERIAL constants "
                         "(space-separated)")
    ap.add_argument("--runtime", default=None,
                    help="Folder containing gfortran runtime DLLs "
                         "(libgfortran-5.dll, libquadmath-0.dll, "
                         "libwinpthread-1.dll, libgcc_s_seh-1.dll). "
                         "Auto-detected from common MSYS2/MinGW locations "
                         "if omitted.")
    ap.add_argument("--no-shim", action="store_true",
                    help="(mode=ccx) Skip the auto-rebuild of the shim DLL. "
                         "Will fail unless the existing DLL already exports "
                         "`umat_` in addition to `umat_user_`.")
    return ap.parse_args()


def main():
    args = parse_args()
    if args.mode == "direct":
        run_direct(args)
    else:
        run_ccx(args)


if __name__ == "__main__":
    main()
