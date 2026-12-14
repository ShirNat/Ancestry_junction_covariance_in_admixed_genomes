#!/usr/bin/env python3
import argparse
import csv
import subprocess
import time
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import tskit


# ARGUMENTS
parser = argparse.ArgumentParser(
    description="Run one production junction simulation replicate."
)
parser.add_argument(
    "--rep",
    required=True,
    type=int,
    help="Replicate identifier and SLiM random seed."
)
args = parser.parse_args()


# PARAMETERS
retention_gens = 2000
rep = args.rep
pop_size = 14000
haplotypes_per_generation = 2 * pop_size


# PATHS
slim_script = Path("junction_sim_14k.slim")

output_root = Path("tree_outputs")
output_root.mkdir(parents=True, exist_ok=True)

run_dir = output_root / f"rep_{rep}"
run_dir.mkdir(parents=True, exist_ok=True)


# SLiM COMMAND
cmd = [
    "slim",
    "-s", str(rep),
    "-d", f"REP={rep}",
    "-d", f"RETENTION_GENS={retention_gens}",
    "-d", f"OUTDIR='{run_dir.as_posix()}/'",
    str(slim_script),
]

print()
print("=" * 75)
print("PRODUCTION SIMULATION")
print("=" * 75)
print()
print("Running:")
print(" ".join(cmd))
print()
print(f"Replicate: {rep}")
print(f"Retained generations: {retention_gens}")
print(f"Expected final cycle: {1899 + retention_gens}")
print(f"Expected retained p2 haplotypes: {haplotypes_per_generation * retention_gens:,}")
print()


# RUN SLiM AND PRINT PROGRESS
start_time = time.perf_counter()

process = subprocess.Popen(
    cmd,
    stdout=subprocess.PIPE,
    stderr=subprocess.STDOUT,
    text=True,
    bufsize=1
)

slim_output = []

for line in process.stdout:
    line = line.rstrip()
    slim_output.append(line)
    print(line, flush=True)

    if line.startswith("PROGRESS\t"):
        fields = {}
        for item in line.split("\t")[1:]:
            key, value = item.split("=", 1)
            fields[key] = int(value)

        completed_generations = fields["retained_gen"]
        total_generations = fields["total_gens"]
        elapsed = time.perf_counter() - start_time
        generations_remaining = total_generations - completed_generations
        seconds_per_generation = elapsed / completed_generations
        eta_seconds = generations_remaining * seconds_per_generation
        estimated_finish = datetime.now() + timedelta(seconds=eta_seconds)

        print()
        print("[CHECKPOINT]")
        print(f"  generations_completed: {completed_generations} / {total_generations}")
        print(f"  elapsed_minutes: {elapsed / 60:.2f}")
        print(f"  estimated_time_remaining: {eta_seconds / 60:.2f} min")
        print(f"  estimated_finish_time: {estimated_finish:%Y-%m-%d %H:%M:%S}")
        print(flush=True)


returncode = process.wait()
runtime = time.perf_counter() - start_time

if returncode != 0:
    raise RuntimeError(f"SLiM failed for replicate {rep}")


# SAVE SLiM LOG
slim_log_path = run_dir / "slim_output.log"
with open(slim_log_path, "w") as handle:
    handle.write("\n".join(slim_output))
    handle.write("\n")


# SIMULATION COMPLETE
print()
print("[CHECKPOINT] SLiM simulation complete")
print(f"  runtime_seconds: {runtime:.3f}")
print(f"  runtime_minutes: {runtime / 60:.2f}")
print(f"  runtime_hours: {runtime / 3600:.2f}")


# TREE PATH
tree_path = run_dir / f"final_retention_{retention_gens}.trees"

if not tree_path.exists():
    raise FileNotFoundError(f"Expected tree file was not created: {tree_path}")

print()
print("[CHECKPOINT] Tree sequence created")
print(f"  path: {tree_path}")


# LOAD TREE SEQUENCE
load_start = time.perf_counter()
ts = tskit.load(tree_path)
load_runtime = time.perf_counter() - load_start

print()
print("[CHECKPOINT] Tree sequence loaded")
print(f"  load_seconds: {load_runtime:.3f}")


# TREE-SEQUENCE SIZE
size_bytes = tree_path.stat().st_size
size_mb = size_bytes / 1024**2
size_gb = size_bytes / 1024**3

final_cycle = 1899 + retention_gens


# RETAINED p2 HAPLOTYPES
print()
print("[CHECKPOINT] Checking retained p2 haplotypes...")

check_start = time.perf_counter()
nodes = ts.tables.nodes
sample_mask = (nodes.flags & tskit.NODE_IS_SAMPLE) != 0
retained_p2_nodes = int(np.count_nonzero(sample_mask & (nodes.population == 2)))
check_runtime = time.perf_counter() - check_start

expected_p2_nodes = haplotypes_per_generation * retention_gens
p2_node_count_matches = retained_p2_nodes == expected_p2_nodes


# NORMALIZED DIAGNOSTICS
mb_per_generation = size_mb / retention_gens
edges_per_generation = ts.num_edges / retention_gens
runtime_per_generation = runtime / retention_gens


# STORE RESULT
row = {
    "rep": rep,
    "retention_generations": retention_gens,
    "final_cycle": final_cycle,
    "slim_runtime_seconds": runtime,
    "runtime_seconds_per_generation": runtime_per_generation,
    "tree_load_seconds": load_runtime,
    "p2_check_seconds": check_runtime,
    "tree_size_bytes": size_bytes,
    "tree_size_mb": size_mb,
    "tree_size_gb": size_gb,
    "mb_per_retained_generation": mb_per_generation,
    "num_individuals": ts.num_individuals,
    "num_nodes": ts.num_nodes,
    "num_edges": ts.num_edges,
    "edges_per_retained_generation": edges_per_generation,
    "num_samples": ts.num_samples,
    "retained_p2_haplotype_nodes": retained_p2_nodes,
    "expected_p2_haplotype_nodes": expected_p2_nodes,
    "p2_node_count_matches": p2_node_count_matches,
}


# REPORT
print()
print("=" * 75)
print("PRODUCTION SIMULATION COMPLETE")
print("=" * 75)
print(f"Replicate: {rep}")
print(f"Retained generations: {retention_gens:,}")
print(f"Final cycle: {final_cycle:,}")
print()
print(f"SLiM runtime: {runtime / 60:.2f} min")
print(f"Tree size: {size_mb:,.2f} MB ({size_gb:.3f} GB)")
print()
print(f"Individuals: {ts.num_individuals:,}")
print(f"Nodes: {ts.num_nodes:,}")
print(f"Edges: {ts.num_edges:,}")
print(f"Samples: {ts.num_samples:,}")
print()
print(f"Retained p2 haplotype nodes: {retained_p2_nodes:,}")
print(f"Expected p2 haplotype nodes: {expected_p2_nodes:,}")
print(f"p2 node count matches: {p2_node_count_matches}")
print()
print(f"MB / retained generation: {mb_per_generation:.3f}")
print(f"Edges / retained generation: {edges_per_generation:,.1f}")


# SAVE SUMMARY
# Each replicate writes its own summary to avoid parallel write conflicts.
summary_path = run_dir / "simulation_summary.csv"

with open(summary_path, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(row.keys()))
    writer.writeheader()
    writer.writerow(row)

print()
print(f"Summary written to: {summary_path}")


# FINAL SUMMARY
print()
print("=" * 75)
print("SIMULATION COMPLETE")
print("=" * 75)
print()
print(
    f"Rep {row['rep']} | "
    f"{row['retention_generations']:,} generations | "
    f"{row['slim_runtime_seconds'] / 60:.2f} min | "
    f"{row['tree_size_gb']:.3f} GB | "
    f"{row['num_edges']:,} edges | "
    f"p2 nodes correct: {row['p2_node_count_matches']}"
)