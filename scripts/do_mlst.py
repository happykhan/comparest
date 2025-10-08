#!/usr/bin/env python3
"""
Generate SLURM sbatch scripts to run mlst (via pixi) over assemblies.
Splits files into at most --max-jobs sbatch scripts, with --per-cmd files per mlst invocation.
"""

import argparse
import math
import shlex
import stat
from pathlib import Path
from typing import List, Optional


def find_fasta_files(data_dir: Path) -> List[Path]:
    exts = {".fna", ".fa", ".fasta"}
    files: List[Path] = []
    if not data_dir.exists():
        raise FileNotFoundError(f"data directory not found: {data_dir}")
    for entry in sorted(data_dir.iterdir()):
        if entry.is_dir():
            for child in entry.iterdir():
                if child.is_file() and child.suffix.lower() in exts:
                    files.append(child.resolve())
        else:
            if entry.is_file() and entry.suffix.lower() in exts:
                files.append(entry.resolve())
    return files


def chunk_list(items: List, n: int):
    for i in range(0, len(items), n):
        yield items[i : i + n]


def write_executable(path: Path, lines: List[str]):
    path.write_text("\n".join(lines) + "\n")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)


def generate_sbatch_jobs(
    fasta_files: List[Path],
    out_dir: Path,
    per_cmd: int = 20,
    cmd_prefix: str = "pixi run mlst",
    relative_to: Optional[Path] = None,
    max_jobs: int = 100,
    slurm_time: str = "02:00:00",
    slurm_mem: str = "4G",
    slurm_cpus: int = 4,
    job_name_prefix: str = "mlst",
    log_dir: Optional[Path] = None,
    dry_run: bool = False,
):
    out_dir.mkdir(parents=True, exist_ok=True)
    scripts_dir = out_dir / "scripts"
    outputs_dir = out_dir / "outputs"
    scripts_dir.mkdir(exist_ok=True)
    outputs_dir.mkdir(exist_ok=True)

    relative_to = relative_to or Path.cwd()
    log_dir = (log_dir or (out_dir / "logs"))
    log_dir.mkdir(parents=True, exist_ok=True)

    total = len(fasta_files)
    if total == 0:
        return scripts_dir, outputs_dir, out_dir / "run_all_mlst_batches.sh"

    n_jobs = min(max_jobs, total)
    files_per_job = int(math.ceil(total / n_jobs))
    job_chunks = list(chunk_list(fasta_files, files_per_job))
    master_lines = ["#!/bin/bash", "set -euo pipefail", ""]

    for j_idx, job_files in enumerate(job_chunks, start=1):
        job_name = f"{job_name_prefix}_{j_idx:03d}"
        script_path = scripts_dir / f"{job_name}.sh"

        header = [
            "#!/bin/bash",
            f"#SBATCH --job-name={job_name}",
            f"#SBATCH --output={str((log_dir / (job_name + '.out')).resolve())}",
            f"#SBATCH --error={str((log_dir / (job_name + '.err')).resolve())}",
            f"#SBATCH --time={slurm_time}",
            f"#SBATCH --mem={slurm_mem}",
            f"#SBATCH --cpus-per-task={slurm_cpus}",
            "set -euo pipefail",
            "",
        ]

        commands: List[str] = []
        subchunks = list(chunk_list(job_files, per_cmd))
        for c_idx, group in enumerate(subchunks, start=1):
            safe_paths = [shlex.quote(str(p.relative_to(relative_to))) for p in group]
            out_file = outputs_dir / f"{job_name}_cmd_{c_idx:03d}.tsv"
            log_file = log_dir / f"{job_name}_cmd_{c_idx:03d}.log"
            cmd = f"{cmd_prefix} {' '.join(safe_paths)} > {shlex.quote(str(out_file))} 2> {shlex.quote(str(log_file))}"
            commands.append(cmd)

        lines = header + commands
        if not dry_run:
            write_executable(script_path, lines)
        master_lines.append(f"sbatch {shlex.quote(str(script_path))}")

    master_path = out_dir / "run_all_mlst_batches.sh"
    if not dry_run:
        write_executable(master_path, master_lines)

    return scripts_dir, outputs_dir, master_path


def main():
    p = argparse.ArgumentParser(description="Generate SLURM sbatch scripts for mlst via pixi")
    p.add_argument("--data-dir", default="ncbi_dataset/data")
    p.add_argument("--out-dir", default="mlst_jobs")
    p.add_argument("--per-cmd", type=int, default=20)
    p.add_argument("--cmd-prefix", default="pixi run mlst")
    p.add_argument("--max-jobs", type=int, default=100)
    p.add_argument("--time", default="02:00:00")
    p.add_argument("--mem", default="4G")
    p.add_argument("--cpus", type=int, default=1)
    p.add_argument("--job-name-prefix", default="mlst")
    p.add_argument("--log-dir", default=None)
    p.add_argument("--dry-run", action="store_true")
    args = p.parse_args()

    fasta_files = find_fasta_files(Path(args.data_dir))
    print(f"Found {len(fasta_files)} fasta files under {args.data_dir}")

    if len(fasta_files) == 0:
        print("No fasta files found - exiting")
        return

    if args.dry_run:
        n_jobs = min(args.max_jobs, len(fasta_files))
        files_per_job = int(math.ceil(len(fasta_files) / n_jobs))
        print(f"Will create {n_jobs} sbatch job(s), approx {files_per_job} file(s) each")
        return

    scripts_dir, outputs_dir, master = generate_sbatch_jobs(
        fasta_files,
        Path(args.out_dir),
        per_cmd=args.per_cmd,
        cmd_prefix=args.cmd_prefix,
        relative_to=Path.cwd(),
        max_jobs=args.max_jobs,
        slurm_time=args.time,
        slurm_mem=args.mem,
        slurm_cpus=args.cpus,
        job_name_prefix=args.job_name_prefix,
        log_dir=Path(args.log_dir) if args.log_dir else None,
        dry_run=False,
    )

    print(f"Wrote scripts to: {scripts_dir}")
    print(f"Per-command outputs will go to: {outputs_dir}")
    print(f"Runner script: {master}")


if __name__ == "__main__":
    main()
