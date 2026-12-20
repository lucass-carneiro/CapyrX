#!/usr/bin/env python3
"""
Convergence-order checker for error norms computed during the run.

Each leg is one run directory. The checker reads one norm file per leg, takes
the resolution N of each leg from its parameter file, and computes the order of every quantity between consecutive
resolutions as

    order = log(E_coarse / E_fine) / log(N_fine / N_coarse),

so the resolutions need not double. The gate is a one-sided floor on the
FINEST pair: a quantity named in --gate passes if its finest-pair order is at
least its floor. The other pairs and the ungated quantities are reported only.

Sources
-------
  thorn    CapyrX_TestMultiPatch's conv_norms grid array
           (capyrx_testmultipatch-conv_norms.it000000.x.tsv), written with
           CapyrX_TestMultiPatch::conv_norms = yes. Quantities:
             interp_face_{rms,max}  interp on interpatch face ghosts
             interp_edge_{rms,max}  interp on interpatch edge/corner ghosts
             d1_{rms,max}           first-derivative errors, valid points
             d2_{rms,max}           second-derivative errors, valid points
           Interpolation includes all pure interpatch ghosts. Only derivative
           norms exclude conv_norms_outer_band cells next to physical faces.
           A quantity with no values (TwoCubes has no edge ghosts) is absent,
           and gating it is a could-not-run.
  carpetx  a CarpetX norm file (norms/<group>.tsv, from CarpetX::out_norm_vars).
           Quantities <var>_rms (the L2norm column) and <var>_max (maxabs),
           for every variable of the group, at the last output time, which
           must be the same in every leg.

The parameter file is the one named in the norm file's header (thorn source),
or <--par-dir>/<leg directory name>.par, since IO::out_dir = $parfile names the
directory after the parameter file (carpetx source, whose files carry no such
header).

Exit codes (the run_checks.sh contract)
    0  every gated quantity reaches its floor
    1  a gated quantity is below its floor
    2  could not run: fewer than two legs, a missing or unreadable file, an
       unknown gated quantity, an empty or non-finite norm, two legs at the
       same N, or legs at different times
"""

import argparse
import math
import re
import sys
from pathlib import Path

THORN_FILE = "capyrx_testmultipatch-conv_norms.it000000.x.tsv"
THORN_QUANTITIES = ("interp_face", "interp_edge", "d1", "d2")


class CannotRun(Exception):
    pass


def read_tsv(path):
    header, rows, parfile = None, [], None
    try:
        lines = path.read_text().splitlines()
    except OSError as e:
        raise CannotRun(f"cannot read {path}: {e}")
    for line in lines:
        if line.startswith("# parameter file:"):
            parfile = line.split(":", 1)[1].strip().strip('"')
        elif line.startswith("# 1:"):
            header = [c.split(":", 1)[1] for c in line[2:].split("\t")]
        elif line.strip() and not line.startswith("#"):
            rows.append([float(v) for v in line.split("\t")])
    if header is None or not rows:
        raise CannotRun(f"{path}: no header or no data")
    return header, rows, parfile


def resolution(parfile, run_dir, n_param):
    path = Path(parfile)
    if not path.is_absolute():
        path = run_dir.parent / path
    try:
        text = path.read_text()
    except OSError as e:
        raise CannotRun(f"cannot read parameter file {path}: {e}")
    m = re.search(r"^\s*(?:[A-Za-z_0-9]+::|\$)" + re.escape(n_param) +
                  r"\s*=\s*([0-9]+)\s*$", text, re.MULTILINE)
    if m is None:
        raise CannotRun(f"{path} sets neither <thorn>::{n_param} nor "
                        f"${n_param} to a plain integer")
    return int(m.group(1))


def load_thorn(run_dir):
    header, rows, parfile = read_tsv(run_dir / THORN_FILE)
    try:
        icount = header.index("conv_count")
        isumsq = header.index("conv_sumsq")
        imax = header.index("conv_max")
    except ValueError:
        raise CannotRun(f"{run_dir / THORN_FILE}: unexpected columns {header}")
    if len(rows) != len(THORN_QUANTITIES):
        raise CannotRun(f"{run_dir / THORN_FILE}: {len(rows)} rows, expected "
                        f"{len(THORN_QUANTITIES)}")
    values, count = {}, 0
    for name, row in zip(THORN_QUANTITIES, rows):
        n = row[icount]
        if n <= 0:
            continue
        count += int(n)
        values[name + "_rms"] = math.sqrt(row[isumsq] / n)
        values[name + "_max"] = row[imax]
    return values, parfile, None, count


def load_carpetx(run_dir, group):
    path = run_dir / "norms" / f"{group}.tsv"
    header, rows, parfile = read_tsv(path)
    last = rows[-1]
    values = {}
    for i, col in enumerate(header):
        m = re.fullmatch(r"[^:]+::(\w+)\.(L2norm|maxabs)", col)
        if m:
            values[m.group(1) + ("_rms" if m.group(2) == "L2norm" else "_max")] = last[i]
    if not values:
        raise CannotRun(f"{path}: no L2norm or maxabs columns")
    return values, parfile, last[header.index("time")], 1


def order(e_coarse, e_fine, n_coarse, n_fine):
    if e_coarse <= 0 or e_fine <= 0:
        return float("nan")
    return math.log(e_coarse / e_fine) / math.log(n_fine / n_coarse)


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("legs", nargs="+", type=Path, help="run directories")
    ap.add_argument("--source", choices=("thorn", "carpetx"), required=True)
    ap.add_argument("--group", help="CarpetX norm file name without .tsv "
                    "(carpetx source)")
    ap.add_argument("--par-dir", type=Path,
                    help="directory holding <leg directory name>.par")
    ap.add_argument("--n-param", default="angular_cells",
                    help="parameter that gives a leg's resolution")
    ap.add_argument("--gate", action="append", default=[],
                    metavar="QUANTITY:FLOOR")
    ap.add_argument("--label", default="", help="name printed in the header")
    args = ap.parse_args()

    try:
        gates = {}
        for g in args.gate:
            name, _, floor = g.rpartition(":")
            if not name:
                raise CannotRun(f"malformed --gate {g}")
            gates[name] = float(floor)
        if len(args.legs) < 2:
            raise CannotRun("need at least two legs")
        if args.source == "carpetx" and not args.group:
            raise CannotRun("--source carpetx needs --group")

        legs = []
        for d in args.legs:
            if args.source == "thorn":
                values, parfile, time, count = load_thorn(d)
            else:
                values, parfile, time, count = load_carpetx(d, args.group)
            if parfile is None:
                if args.par_dir is None:
                    raise CannotRun(f"{d}: the norm file names no parameter "
                                    "file; give --par-dir")
                parfile = str(args.par_dir / f"{d.name}.par")
            n = resolution(parfile, d, args.n_param)
            legs.append((n, d, values, time, count))
        legs.sort(key=lambda leg: leg[0])

        ns = [leg[0] for leg in legs]
        if len(set(ns)) != len(ns):
            raise CannotRun(f"two legs share a resolution: {ns}")
        times = [leg[3] for leg in legs]
        if times[0] is not None and \
                max(times) - min(times) > 1e-10 * max(1.0, abs(max(times))):
            raise CannotRun(f"legs end at different times: {times}")
        names = sorted(set.intersection(*(set(leg[2]) for leg in legs)))
        unknown = sorted(set(gates) - set(names))
        if unknown:
            raise CannotRun(f"unknown gated quantities {unknown}; known: {names}")
        for n, d, values, _, _ in legs:
            for q in names:
                if not math.isfinite(values[q]) or values[q] <= 0:
                    raise CannotRun(f"N={n} ({d}): {q} = {values[q]}")
    except CannotRun as e:
        print(f"RESULT: CANNOT-RUN -- {e}")
        sys.exit(2)

    print("=" * 78)
    print(f"Norm convergence {args.label} ({args.source})".rstrip())
    print("=" * 78)
    for n, d, _, time, _ in legs:
        print(f"  N={n}: {d}" + (f"  (t = {time:.6g})" if time is not None else ""))
    print(f"Rows checked against ground truth: {sum(leg[4] for leg in legs)}")
    print()
    head = "".join(f" {'N=' + str(n):>11s}" for n in ns)
    pairs = "".join(f" {str(ns[i]) + '->' + str(ns[i + 1]):>9s}"
                    for i in range(len(ns) - 1))
    print(f"{'quantity':18s}{head}{pairs}  floor")
    fail = []
    for q in names:
        es = [leg[2][q] for leg in legs]
        os_ = [order(es[i], es[i + 1], ns[i], ns[i + 1])
               for i in range(len(ns) - 1)]
        floor = gates.get(q)
        mark = ""
        if floor is not None:
            mark = f"  {floor:.2f}"
            if not os_[-1] >= floor:
                mark += "  FAIL"
                fail.append(f"{q} order {os_[-1]:.3f} < floor {floor}")
        print(f"{q:18s}" + "".join(f" {e:11.4e}" for e in es) +
              "".join(f" {o:9.3f}" for o in os_) + mark)

    print("-" * 78)
    if fail:
        print("RESULT: FAIL -- " + "; ".join(fail))
        sys.exit(1)
    print(f"RESULT: PASS -- {len(gates)} gated quantities reach their floors "
          f"at N={ns[-2]}->{ns[-1]}")
    sys.exit(0)


if __name__ == "__main__":
    main()
