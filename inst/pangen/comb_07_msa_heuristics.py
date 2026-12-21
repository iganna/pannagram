#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Per-locus MSA of the LONG loci with Boundary D (inst/msa_heuristics), no MAFFT.

Input: --inputs-list, a file with the paths of the per-genome files written by
comb_05: line n of every file is locus n of that genome (empty line = the genome
is absent in the locus). Every nonempty line has the flanks of comb_05: A x 30
at the start and T x 30 at the end.

Output: <outdir>/locus_<n>.fasta for every locus, with the genome names as the
headers (an empty locus -> an empty file). The flanks are aligned as they are:
removed before D and put back after it, so comb_10 can strip them by the base
coordinates.

A locus whose file is already there and is newer than the inputs is not aligned
again: a restart after an interruption completes only the missing loci. A locus
that fails is reported with the reason, and the step exits with an error.
"""

import argparse
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import List, Tuple, Optional, Dict

# Uniform logging shared with the other pangen steps (see inst/utils/comb_logging.py)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "utils"))
from comb_logging import Logger, add_log_args

# One thread of BLAS per process: the loci are parallel, not the algebra
for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ.setdefault(var, "1")

# The aligner: inst/msa_heuristics of this installation
path_inst = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, path_inst)
import msa_heuristics
from msa_heuristics.refine import align_locus, kernel

GAP = "-"
N_FLANK = 30
TIMING_COLUMNS = ["locus", "n_seq", "n_unique", "impl", "reason", "passes", "accepted",
                  "t_a", "t_refine", "t_total"]


# -------------------------
# FASTA helpers
# -------------------------

def build_fasta(headers: List[str], seqs: List[str]) -> str:
    out = []
    for h, s in zip(headers, seqs):
        out.append(f">{h}")
        out.append(s)
    return "\n".join(out) + "\n"


# -------------------------
# IO utils
# -------------------------

def read_inputs_list(path: str) -> List[str]:
    with open(path, "r", encoding="utf-8") as f:
        files = [ln.strip() for ln in f if ln.strip()]
    if not files:
        raise ValueError("inputs-list is empty")
    return files

def ensure_dir(p: str) -> None:
    os.makedirs(p, exist_ok=True)

# Parallel filesystems (GPFS/NFS) occasionally return a transient error when many
# workers create small files in the same directory, so retry with a short backoff.
WRITE_RETRY_SLEEPS = (1.0, 2.0, 4.0)

def write_locus_fasta(out_path: str, headers: List[str], seqs: List[str]) -> None:
    tmp = out_path + ".tmp"
    payload = build_fasta(headers, seqs) if headers else ""
    for attempt, delay in enumerate(WRITE_RETRY_SLEEPS + (None,)):
        try:
            with open(tmp, "w", encoding="utf-8", newline="\n") as f:
                f.write(payload)
            os.replace(tmp, out_path)
            return
        except OSError as e:
            try:
                os.remove(tmp)
            except OSError:
                pass
            if delay is None:
                raise
            print("[write retry %d/%d] %s: %s: %s"
                  % (attempt + 1, len(WRITE_RETRY_SLEEPS), out_path, type(e).__name__, e),
                  file=sys.stderr)
            time.sleep(delay)

def locus_path(outdir: str, locus_no: int) -> str:
    return os.path.join(outdir, f"locus_{locus_no}.fasta")


# -------------------------
# Flanks
# -------------------------

def strip_flanks(name: str, s: str, n_flank: int) -> str:
    """The core of a sequence: exactly n_flank bases removed at each side."""
    flank_beg = "A" * n_flank
    flank_end = "T" * n_flank
    if len(s) < 2 * n_flank or not s.startswith(flank_beg) or not s.endswith(flank_end):
        raise ValueError(f"sequence of {name} has no flanks A x {n_flank} ... T x {n_flank}")
    return s[n_flank:len(s) - n_flank]


# -------------------------
# Worker
# -------------------------

def align_cores(cores: List[str]) -> Tuple[List[str], Dict]:
    """Aligned cores; empty cores become gaps over the width of the others."""
    idx = [i for i, c in enumerate(cores) if c]
    if not idx:
        return list(cores), {"impl": "flanks_only"}
    rows, info = align_locus([cores[i] for i in idx])
    out = [GAP * len(rows[0])] * len(cores)
    for i, row in zip(idx, rows):
        out[i] = row
    return out, info

def process_one_locus(locus_no: int,
                      genome_names: List[str],
                      locus_lines: List[str],
                      outdir: str,
                      n_flank: int,
                      uppercase: bool,
                      strip_spaces: bool) -> Tuple[int, str, Dict]:

    t0 = time.perf_counter()

    # Collect only non-empty ones.
    headers: List[str] = []
    seqs: List[str] = []
    for name, s in zip(genome_names, locus_lines):
        if strip_spaces:
            s = s.strip()
        if not s:
            continue
        if uppercase:
            s = s.upper()
        headers.append(name)
        seqs.append(s)

    out_path = locus_path(outdir, locus_no)

    try:
        # If all are empty, we write an empty locus and OK.
        if not seqs:
            write_locus_fasta(out_path, [], [])
            return locus_no, "ok", {"impl": "empty"}

        cores = [strip_flanks(h, s, n_flank) for h, s in zip(headers, seqs)]
        rows, info = align_cores(cores)
        flank_beg = "A" * n_flank
        flank_end = "T" * n_flank
        aligned = [flank_beg + r + flank_end for r in rows]

        write_locus_fasta(out_path, headers, aligned)
        info["t_total"] = time.perf_counter() - t0
        return locus_no, "ok", info

    except Exception as e:
        return locus_no, "error", {"error": f"{type(e).__name__}: {e}"}


# -------------------------
# Main
# -------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser("Per-locus MSA (Boundary D) -> per-locus FASTA outputs")
    p.add_argument("--inputs-list", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--n-flank", type=int, default=N_FLANK,
                   help="Length of the A/T flanks added by comb_05 (default: 30).")
    p.add_argument("--threads", type=int, default=8,
                   help="Parallel loci, one long-lived process per thread.")
    p.add_argument("--uppercase", action="store_true")
    p.add_argument("--strip-spaces", action="store_true")
    p.add_argument("--expected-lines", type=int, default=0)
    p.add_argument("--progress-every", type=int, default=2000)
    add_log_args(p)  # logging (uniform with the R steps)
    return p.parse_args()

def format_timing(locus_no: int, info: Dict) -> str:
    row = [locus_no, info.get("n", 0), info.get("n_unique", 0), info.get("impl", ""),
           info.get("reason", ""), info.get("passes", 0), info.get("accepted", 0),
           "%.4f" % info.get("t_a", 0.), "%.4f" % info.get("t_refine", 0.),
           "%.4f" % info.get("t_total", 0.)]
    return "\t".join(str(x) for x in row) + "\n"

def main() -> int:
    args = parse_args()

    in_files = read_inputs_list(args.inputs_list)
    genome_names = [os.path.basename(p) for p in in_files]

    ensure_dir(args.outdir)

    # A locus file older than an input belongs to another run of comb_05
    time_inputs = max(os.path.getmtime(p) for p in in_files)

    # ---- Logging (uniform with the R steps) ----
    log = Logger(args.path_log, args.log_level, script=os.path.basename(__file__))
    log.log("inputs-list: %s" % args.inputs_list)
    log.log("outdir:      %s" % args.outdir)
    log.log("genomes:     %d" % len(in_files))
    log.log("aligner: boundary_d (%s)  simd: %s  threads: %d"
            % (os.path.dirname(msa_heuristics.__file__), "yes" if kernel() else "no", args.threads))

    # Per-locus timings: appended, so a restart keeps the loci done before it
    file_timing = os.path.join(args.path_log, "timings.tsv") if args.path_log else None
    fh_timing = None
    if file_timing:
        new_file = not os.path.exists(file_timing)
        fh_timing = open(file_timing, "a", encoding="utf-8")
        if new_file:
            fh_timing.write("\t".join(TIMING_COLUMNS) + "\n")

    infhs = [open(p, "r", encoding="utf-8", newline="") for p in in_files]

    locus_no = 0
    n_skip = 0
    futures = []
    errors: List[Tuple[int, str]] = []
    n_impl: Dict[str, int] = {}
    t_a = t_refine = 0.

    with ProcessPoolExecutor(max_workers=max(1, args.threads)) as pool:
        try:
            while True:
                lines: List[Optional[str]] = []
                any_eof = False
                for fh in infhs:
                    s = fh.readline()
                    if s == "":
                        any_eof = True
                        lines.append(None)
                    else:
                        lines.append(s.rstrip("\n"))

                if any_eof:
                    if not all(x is None for x in lines):
                        raise RuntimeError("Input files have different number of lines (EOF mismatch).")
                    break

                locus_no += 1
                if args.expected_lines and locus_no > args.expected_lines:
                    raise RuntimeError(f"Read more than expected-lines={args.expected_lines}")

                # Done before an interruption
                out_path = locus_path(args.outdir, locus_no)
                if os.path.exists(out_path) and os.path.getmtime(out_path) > time_inputs:
                    n_skip += 1
                    continue

                locus_lines = [x for x in lines if x is not None]  # type: ignore

                futures.append(pool.submit(
                    process_one_locus,
                    locus_no,
                    genome_names,
                    locus_lines,
                    args.outdir,
                    args.n_flank,
                    args.uppercase,
                    args.strip_spaces
                ))

                if args.progress_every and locus_no % args.progress_every == 0:
                    print(f"[queued] loci: {locus_no}", file=sys.stderr)

            ok = 0
            for fut in as_completed(futures):
                fut_locus_no, status, info = fut.result()
                if status != "ok":
                    errors.append((fut_locus_no, info["error"]))
                    log.loop("locus %d: %s" % (fut_locus_no, info["error"]))
                    continue
                ok += 1
                impl = info.get("impl", "") + ("(%s)" % info["reason"] if info.get("reason") else "")
                n_impl[impl] = n_impl.get(impl, 0) + 1
                t_a += info.get("t_a", 0.)
                t_refine += info.get("t_refine", 0.)
                if fh_timing:
                    fh_timing.write(format_timing(fut_locus_no, info))

            if args.expected_lines and locus_no != args.expected_lines:
                raise RuntimeError(f"Expected {args.expected_lines} loci, got {locus_no}")

            log.log("DONE: aligner=boundary_d genomes=%d loci=%d aligned=%d skipped(done before)=%d "
                    "errors=%d elapsed=%.1fs"
                    % (len(in_files), locus_no, ok, n_skip, len(errors), log.elapsed()), echo=True)
            log.log("time A: %.1fs  time refine: %.1fs  (sum over loci)" % (t_a, t_refine))
            log.log("implementations: %s" % ", ".join("%s=%d" % kv for kv in sorted(n_impl.items())))

            if errors:
                errors.sort()
                for no, msg in errors[:50]:
                    log.log("ERROR locus %d: %s" % (no, msg), echo=True)
                if len(errors) > 50:
                    log.log("... (+%d more errors)" % (len(errors) - 50), echo=True)
                print(f"Error: {len(errors)} of {locus_no} loci were not aligned, "
                      f"inputs: {args.inputs_list}", file=sys.stderr)
                return 1

            print(f"[done] aligner=boundary_d genomes={len(in_files)} loci={locus_no} "
                  f"aligned={ok} skipped={n_skip}", file=sys.stderr)
            return 0

        finally:
            for fh in infhs:
                try:
                    fh.close()
                except Exception:
                    pass
            if fh_timing:
                fh_timing.close()

if __name__ == "__main__":
    raise SystemExit(main())
