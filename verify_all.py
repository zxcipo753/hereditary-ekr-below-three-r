"""Run every standalone certificate in a fresh interpreter. Python 3.8 or later."""
from pathlib import Path
import subprocess
import sys

PROGRAMS = (
    "verify_cover.py",
    "verify_cross_triples.py",
    "verify_endpoint_absorption.py",
    "verify_endpoint_cut.py",
    "verify_endpoint_cutoff.py",
    "verify_endpoint_rows.py",
    "verify_five_defects.py",
    "verify_flag.py",
    "verify_flag_extensions.py",
    "verify_flow.py",
    "verify_hosting.py",
    "verify_limits.py",
    "verify_mixed.py",
    "verify_rank5.py",
    "verify_rank_four_weights.py",
    "verify_residual.py",
    "verify_seven_core.py",
    "verify_six_core.py",
    "verify_small_endpoint.py",
    "verify_spanned.py",
    "verify_star.py",
    "verify_traces.py",
    "verify_triple_kernels.py",
    "verify_two_deletions.py",
    "verify_two_limit.py",
    "verify_uniform.py",
    "verify_weighted_constant.py",
)


def main():
    root = Path(__file__).resolve().parent
    directory = root / "verifiers"
    installed = {path.name for path in directory.glob("verify_*.py")}
    if installed != set(PROGRAMS):
        raise RuntimeError("Verification manifest mismatch: " + str(installed ^ set(PROGRAMS)))
    flags = ["-I", "-B"]
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    for program in PROGRAMS:
        print("Running " + program, flush=True)
        subprocess.run([sys.executable, *flags, str(directory / program)], cwd=root, check=True)
    print("Running verify_star.py --coefficient 343/125 --block 200000 0", flush=True)
    subprocess.run(
        [sys.executable, *flags, str(directory / "verify_star.py"),
         "--coefficient", "343/125", "--block", "200000", "0"],
        cwd=root,
        check=True,
    )
    print("PASS: all {} standalone verifiers and large-rank 343/125 block (optimization level {}).".format(
        len(PROGRAMS), sys.flags.optimize))


if __name__ == "__main__":
    main()
