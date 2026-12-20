"""Small independent checks on the actual C++ potential limiter and Python driver."""

import os
from pathlib import Path
import subprocess

import pytest

from vortex_check import select
from smooth_vortex import check_support


def test_smoothing_does_not_leak(monkeypatch):
    for key in (
        "QES_CURL",
        "QES_CURL_SMOOTH",
        "QES_SKEW",
        "GAP_SIGNED_ALONG",
        "GAP_VORTEX_SCALE",
        "GAP_VORTEX_PROFILE",
    ):
        monkeypatch.setenv(key, "old")
    select("signed", "skew25-1x")
    assert os.environ["QES_CURL_SMOOTH"] == "1"
    assert os.environ["QES_CURL"] == "0.25"
    assert os.environ["QES_SKEW"] == os.environ["GAP_SIGNED_ALONG"] == "1"
    select("original", "loop50-2x")
    assert os.environ["QES_CURL_SMOOTH"] == "2"
    assert os.environ["QES_CURL"] == "0.5"
    assert "QES_SKEW" not in os.environ and "GAP_SIGNED_ALONG" not in os.environ
    for control in ("skew25", "loop50", "off", 1.0):
        select("signed", control)
        assert "QES_CURL_SMOOTH" not in os.environ


def test_support_check():
    raw = dict(loops=10, cells=15, faces_w=8, max_div=1e-8)
    check_support(raw, raw)
    for k, value in (("loops", 9), ("cells", 14), ("faces_w", 7), ("max_div", 0.01)):
        with pytest.raises(ValueError):
            check_support({**raw, k: value}, raw)


def test_native_limiter(tmp_path):
    """Compare with analytically known envelopes including holes and sign changes."""
    program = r"""
#include <cassert>
#include <cmath>
#include <functional>
#include <map>
#include <queue>
#include "smooth_edges.h"

struct Grid {
    long nx() const { return 16; }
    long ny() const { return 16; }
    double dx() const { return 1; }
    double dy() const { return 2; }
    double dz_array[7] = {1,1,1,2,3,4,5};
};
struct Edge { double psi, w=1, h=100, limit=0; };
using Edges=std::map<long,Edge>;
int main() {
    Grid d;
    const long f=2*(256*2+16*3+2);
    Edges line;
    for(int i=0;i<5;++i) line[f+2*i]={10};
    line[f+4].psi=0.25;
    Edges loose=line;
    assert(taper_potential(d,line,1)==4);
    assert(line.at(f).psi==1 && line.at(f+2).psi==1.25 && line.at(f+4).psi==0.25);
    assert(line.at(f+6).psi==1.25 && line.at(f+8).psi==1);
    assert(taper_potential(d,line,1)==0);
    taper_potential(d,loose,2);
    assert(loose.at(f).psi==2 && loose.at(f+2).psi==2.25);

    // Independent transverse components. A missing edge separates the two islands.
    Edges partial;
    for(int i : {0,1,2,4,5}) partial[f+1+32*i]={-20};
    partial[f+32*2]={5};
    partial[f+1+32*5]={20};
    taper_potential(d,partial,1);
    assert(partial.size()==6 && partial.at(f+32*2).psi==1);
    assert(partial.at(f+1).psi==-2 && partial.at(f+1+32).psi==-4);
    assert(partial.at(f+1+64).psi==-2);
    assert(partial.at(f+1+128).psi==-1 && partial.at(f+1+160).psi==1);

    // Vertical taper follows true layer thicknesses 1, 1, 2, 3 m.
    Edges column;
    for(int i=0;i<3;++i) column[f+512*i]={-8,100,1};
    taper_potential(d,column,1);
    assert(column.at(f).psi==-1 && column.at(f+512).psi==-2 && column.at(f+1024).psi==-3);
}
"""
    executable = tmp_path / "limiter"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-pedantic-errors",
            "-I",
            str(Path(__file__).parent),
            "-x",
            "c++",
            "-",
            "-o",
            str(executable),
        ],
        input=program,
        text=True,
        check=True,
    )
    subprocess.run([executable], check=True)
