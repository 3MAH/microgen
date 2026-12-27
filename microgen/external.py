"""Wrapper around the Mmg remeshing tools."""

from __future__ import annotations

import subprocess


class MmgError(Exception):
    """Raised when an mmg command fails."""


class Mmg:
    """Wrapper around the ``mmg2d_O3`` / ``mmgs_O3`` / ``mmg3d_O3`` binaries.

    Each method exposes the underlying mmg CLI flags as keyword arguments
    using the same short names as the binaries themselves (``input``,
    ``output``, ``ls``, ``nr``, ``A``, ``ar``, ...). See the
    `mmg documentation <https://www.mmgtools.org/mmg-remesher-try-mmg/mmg-remesher-options>`_
    for the full reference.

    A larger redesign of this interface is planned; for now it intentionally
    mirrors the original flat-kwarg shape.
    """

    @staticmethod
    def _run_mmg_command(cmd: list[str]) -> None:
        try:
            subprocess.check_output(cmd, stderr=subprocess.STDOUT)
        except (subprocess.CalledProcessError, FileNotFoundError) as error:
            mmg_failed_command = " ".join(cmd)
            raise MmgError(
                f"mmg command '{mmg_failed_command}' failed",
            ) from error

    @staticmethod
    def mmg2d(
        d=None,
        h=None,
        m=None,
        v=None,
        val=None,
        default=None,
        input=None,
        output=None,
        solution=None,
        metric=None,
        A=None,
        ar=None,
        hausd=None,
        hgrad=None,
        hmax=None,
        hmin=None,
        hsiz=None,
        lag=None,
        ls=None,
        _3dMedit=None,
        noinsert=None,
        nomove=None,
        nosurf=None,
        noswap=None,
        nr=None,
        nreg=None,
        nsd=None,
        optim=None,
        opnbdy=None,
        rmc=None,
    ):
        """Run mmg2d_O3 from the command line with given arguments."""
        cmd = ["mmg2d_O3"]
        if d:
            cmd.append("-d")
        if h:
            cmd.append("-h")
        if m:
            if isinstance(m, bool):
                m = ""
            cmd.extend(["-m", str(m)])
        if v:
            if isinstance(v, bool):
                v = 1
            cmd.extend(["-v", str(v)])
        if val:
            cmd.append("-val")
        if default:
            cmd.append("-default")
        if input:
            cmd.extend(["-in", input])
        if output:
            cmd.extend(["-out", output])
        if solution:
            cmd.extend(["-sol", solution])
        if metric:
            cmd.extend(["-met", metric])
        if A:
            cmd.append("-A")
        if ar:
            cmd.extend(["-ar", str(ar)])
        if hausd:
            cmd.extend(["-hausd", str(hausd)])
        if hgrad:
            cmd.extend(["-hgrad", str(hgrad)])
        if hmax:
            cmd.extend(["-hmax", str(hmax)])
        if hmin:
            cmd.extend(["-hmin", str(hmin)])
        if hsiz:
            cmd.extend(["-hsiz", str(hsiz)])
        if lag or lag == 0:
            if isinstance(lag, bool):
                lag = 0
            cmd.extend(["-lag", str(lag)])
        if ls or ls == 0:
            ls_value = ls
            if isinstance(ls_value, bool):
                ls_value = 0
            cmd.extend(["-ls", str(ls_value)])
        if _3dMedit:
            cmd.extend(["-3dMedit", str(_3dMedit)])
        if noinsert:
            cmd.append("-noinsert")
        if nomove:
            cmd.append("-nomove")
        if nosurf:
            cmd.append("-nosurf")
        if noswap:
            cmd.append("-noswap")
        if nr:
            cmd.append("-nr")
        if nreg:
            cmd.extend(["-nreg", str(nreg)])
        if nsd:
            cmd.extend(["-nsd", str(nsd)])
        if optim:
            cmd.append("-optim")
        if opnbdy:
            cmd.append("-opnbdy")
        if rmc:
            cmd.extend(["-rmc", str(rmc)])

        Mmg._run_mmg_command(cmd)

    @staticmethod
    def mmgs(
        d=None,
        h=None,
        m=None,
        v=None,
        val=None,
        default=None,
        input=None,
        output=None,
        solution=None,
        metric=None,
        A=None,
        ar=None,
        hausd=None,
        hgrad=None,
        hmax=None,
        hmin=None,
        hsiz=None,
        ls=None,
        noinsert=None,
        nomove=None,
        nosurf=None,
        noswap=None,
        nr=None,
        nreg=None,
        nsd=None,
        optim=None,
        rn=None,
    ):
        """Run mmgs_O3 from the command line with given arguments."""
        cmd = ["mmgs_O3"]
        if d:
            cmd.append("-d")
        if h:
            cmd.append("-h")
        if m:
            if isinstance(m, bool):
                m = ""
            cmd.extend(["-m", str(m)])
        if v:
            if isinstance(v, bool):
                v = 1
            cmd.extend(["-v", str(v)])
        if val:
            cmd.append("-val")
        if default:
            cmd.append("-default")
        if input:
            cmd.extend(["-in", input])
        if output:
            cmd.extend(["-out", output])
        if solution:
            cmd.extend(["-sol", solution])
        if metric:
            cmd.extend(["-met", metric])
        if A:
            cmd.append("-A")
        if ar:
            cmd.extend(["-ar", str(ar)])
        if hausd:
            cmd.extend(["-hausd", str(hausd)])
        if hgrad:
            cmd.extend(["-hgrad", str(hgrad)])
        if hmax:
            cmd.extend(["-hmax", str(hmax)])
        if hmin:
            cmd.extend(["-hmin", str(hmin)])
        if hsiz:
            cmd.extend(["-hsiz", str(hsiz)])
        if ls or ls == 0:
            ls_value = ls
            if isinstance(ls_value, bool):
                ls_value = 0
            cmd.extend(["-ls", str(ls_value)])
        if noinsert:
            cmd.append("-noinsert")
        if nomove:
            cmd.append("-nomove")
        if nosurf:
            cmd.append("-nosurf")
        if noswap:
            cmd.append("-noswap")
        if nr:
            cmd.append("-nr")
        if nreg:
            cmd.extend(["-nreg", str(nreg)])
        if nsd:
            cmd.extend(["-nsd", str(nsd)])
        if optim:
            cmd.append("-optim")
        if rn:
            cmd.append("-rn")
        Mmg._run_mmg_command(cmd)

    @staticmethod
    def mmg3d(
        d=None,
        h=None,
        m=None,
        v=None,
        val=None,
        default=None,
        input=None,
        output=None,
        solution=None,
        metric=None,
        A=None,
        ar=None,
        octree=None,
        hausd=None,
        hgrad=None,
        hmax=None,
        hmin=None,
        hsiz=None,
        lag=None,
        ls=None,
        nofem=None,
        noinsert=None,
        nomove=None,
        nosurf=None,
        noswap=None,
        nr=None,
        nreg=None,
        nsd=None,
        optim=None,
        optimLES=None,
        opnbdy=None,
        rmc=None,
        rn=None,
    ):
        """Run mmg3d_O3 from the command line with given arguments."""
        cmd = ["mmg3d_O3"]
        if d:
            cmd.append("-d")
        if h:
            cmd.append("-h")
        if m:
            if isinstance(m, bool):
                m = ""
            cmd.extend(["-m", str(m)])
        if v:
            if isinstance(v, bool):
                v = 1
            cmd.extend(["-v", str(v)])
        if val:
            cmd.append("-val")
        if default:
            cmd.append("-default")
        if input:
            cmd.extend(["-in", input])
        if output:
            cmd.extend(["-out", output])
        if solution:
            cmd.extend(["-sol", solution])
        if metric:
            cmd.extend(["-met", metric])
        if A:
            cmd.append("-A")
        if ar:
            cmd.extend(["-ar", str(ar)])
        if octree:
            cmd.extend(["-octree", str(octree)])
        if hausd:
            cmd.extend(["-hausd", str(hausd)])
        if hgrad:
            cmd.extend(["-hgrad", str(hgrad)])
        if hmax:
            cmd.extend(["-hmax", str(hmax)])
        if hmin:
            cmd.extend(["-hmin", str(hmin)])
        if hsiz:
            cmd.extend(["-hsiz", str(hsiz)])
        if lag or lag == 0:
            if isinstance(lag, bool):
                lag = 0
            cmd.extend(["-lag", str(lag)])
        if ls or ls == 0:
            ls_value = ls
            if isinstance(ls_value, bool):
                ls_value = 0
            cmd.extend(["-ls", str(ls_value)])
        if nofem:
            cmd.append("-nofem")
        if noinsert:
            cmd.append("-noinsert")
        if nomove:
            cmd.append("-nomove")
        if nosurf:
            cmd.append("-nosurf")
        if noswap:
            cmd.append("-noswap")
        if nr:
            cmd.append("-nr")
        if nreg:
            cmd.extend(["-nreg", str(nreg)])
        if nsd:
            cmd.extend(["-nsd", str(nsd)])
        if optim:
            cmd.append("-optim")
        if optimLES:
            cmd.append("-optimLES")
        if opnbdy:
            cmd.append("-opnbdy")
        if rmc:
            cmd.extend(["-rmc", str(rmc)])
        if rn:
            cmd.append("-rn")

        Mmg._run_mmg_command(cmd)
