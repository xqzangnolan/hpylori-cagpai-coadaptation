"""Run Prokka on a directory of .fasta files or an assembly manifest."""

import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import re
import shutil
import subprocess
import tempfile
from pathlib import Path


def annotate(prokka, output_dir, proteins, cpus, sample, assembly):
    destination = output_dir / sample
    if destination.exists():
        gff = destination / f"{sample}.gff"
        if gff.is_file() and gff.stat().st_size:
            print(f"{sample}: output already exists")
            return True
        print(f"{sample}: existing directory without a usable GFF: {destination}")
        return False

    with tempfile.TemporaryDirectory(dir=output_dir) as temporary:
        output = Path(temporary) / sample
        command = [
            prokka, "--outdir", str(output), "--force", "--rawproduct",
            "--prefix", sample, "--locustag", sample, "--genus", "Helicobacter",
            "--species", "pylori", "--strain", sample, "--kingdom", "Bacteria",
            "--usegenus", "--proteins", str(proteins), "--cpus", str(cpus),
            "--evalue", "1e-12", str(assembly),
        ]
        with (output_dir / f"{sample}.prokka.log").open("w") as log:
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
        gff = output / f"{sample}.gff"
        if result.returncode or not gff.is_file() or not gff.stat().st_size:
            return False
        output.rename(destination)
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="FASTA directory or assembly TSV")
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--proteins", required=True, type=Path)
    parser.add_argument("--prokka", default="prokka")
    parser.add_argument("--cpus", type=int, default=4)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    if args.jobs < 1 or args.cpus < 0 or (args.cpus == 0 and args.jobs != 1):
        parser.error("use positive job and CPU counts, or --jobs 1 with --cpus 0")
    proteins = args.proteins.resolve()
    if not proteins.is_file():
        parser.error(f"reference protein FASTA not found: {proteins}")
    prokka = shutil.which(args.prokka)
    if prokka is None:
        parser.error(f"Prokka executable not found: {args.prokka}")
    if args.input.is_dir():
        paths = sorted(path for path in args.input.glob("*.fasta") if path.is_file())
        records = [(path.stem, path.resolve()) for path in paths]
    elif args.input.is_file():
        with args.input.open(newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not {"sample", "assembly"}.issubset(reader.fieldnames or []):
                parser.error("manifest requires sample and assembly columns")
            records = [
                (row["sample"], (args.input.parent / row["assembly"]).resolve())
                if row["assembly"] else (row["sample"], None)
                for row in reader
            ]
    else:
        parser.error(f"input does not exist: {args.input}")

    samples = {}
    for sample, assembly in records:
        if not sample or not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", sample) or sample in samples:
            parser.error(f"invalid or duplicate sample: {sample!r}")
        if assembly is None or not assembly.is_file():
            parser.error(f"{sample}: assembly not found: {assembly}")
        samples[sample] = assembly
    if not samples:
        parser.error(f"no assemblies found in {args.input}")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        tasks = {
            sample: executor.submit(
                annotate, prokka, args.output_dir, proteins, args.cpus, sample, assembly
            )
            for sample, assembly in samples.items()
        }
        failed = [sample for sample, task in tasks.items() if not task.result()]
    if failed:
        parser.exit(1, "Prokka failed for: " + ", ".join(failed) + "\n")


if __name__ == "__main__":
    main()
