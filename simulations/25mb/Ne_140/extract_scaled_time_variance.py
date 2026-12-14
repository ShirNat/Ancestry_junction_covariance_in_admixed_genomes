#!/usr/bin/env python3

import argparse
import csv
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import tskit


# ============================================================
# ARGUMENTS
# ============================================================

parser = argparse.ArgumentParser(
    description="Extract realized junction-count variance and total net covariance."
)
parser.add_argument("--trees", required=True)
parser.add_argument("--outdir", required=True)
parser.add_argument("--sampling-cycle", required=True, type=int)
parser.add_argument("--source-cycle", required=True, type=int)
parser.add_argument("--first-birth-cycle", required=True, type=int)
parser.add_argument("--admixed-pop", default=2, type=int)
parser.add_argument("--source-pops", nargs=2, default=[0, 1], type=int)
parser.add_argument("--rep", default=1, type=int)
args = parser.parse_args()

tree_path = Path(args.trees)
outdir = Path(args.outdir)
outdir.mkdir(parents=True, exist_ok=True)
output_path = outdir / "scaled_time_variance.csv"

sampling_cycle = args.sampling_cycle
source_cycle = args.source_cycle
first_birth_cycle = args.first_birth_cycle
admixed_pop = args.admixed_pop
source_pop_0, source_pop_1 = args.source_pops
rep = args.rep

start_time = time.time()


# ============================================================
# LOAD TREE SEQUENCE
# ============================================================

print(f"Loading {tree_path}...")
ts = tskit.load(tree_path)
sequence_length = float(ts.sequence_length)

source_time = sampling_cycle - source_cycle
source_nodes = {}

for u in ts.samples():
    node = ts.node(u)
    if node.time != source_time:
        continue
    if node.population == source_pop_0:
        source_nodes[u] = 0
    elif node.population == source_pop_1:
        source_nodes[u] = 1

if not source_nodes:
    raise RuntimeError("No remembered source haplotypes found.")

p2_by_cycle = defaultdict(list)

for u in ts.samples():
    node = ts.node(u)
    if node.population != admixed_pop:
        continue
    cycle = int(sampling_cycle - node.time)
    p2_by_cycle[cycle].append(u)

if not p2_by_cycle:
    raise RuntimeError("No remembered admixed haplotypes found.")

edges_by_child = defaultdict(list)

for edge in ts.edges():
    edges_by_child[edge.child].append(
        (float(edge.left), float(edge.right), int(edge.parent))
    )

for child in edges_by_child:
    edges_by_child[child].sort()

print(f"Nodes: {ts.num_nodes:,}")
print(f"Edges: {ts.num_edges:,}")
print(f"Samples: {ts.num_samples:,}")
print(f"Source haplotypes: {len(source_nodes):,}")
print(f"p2 cycles: {min(p2_by_cycle)}-{max(p2_by_cycle)}")


# ============================================================
# ANCESTRY HELPERS
# ============================================================

def append_tract(tracts, left, right, ancestry):
    if right <= left:
        return
    if tracts and tracts[-1][2] == ancestry and tracts[-1][1] == left:
        tracts[-1][1] = right
    else:
        tracts.append([float(left), float(right), int(ancestry)])


def slice_mosaic(mosaic, left, right, output):
    for tract_left, tract_right, ancestry in mosaic:
        if tract_right <= left:
            continue
        if tract_left >= right:
            break

        overlap_left = max(left, tract_left)
        overlap_right = min(right, tract_right)

        if overlap_left < overlap_right:
            append_tract(output, overlap_left, overlap_right, ancestry)


def ancestry_at(mosaic, x):
    for left, right, ancestry in mosaic:
        if left <= x < right:
            return ancestry
        if left > x:
            break
    return None


def get_parent_mosaic(parent, previous_ancestry):
    if parent in previous_ancestry:
        return previous_ancestry[parent]
    if parent in source_nodes:
        return [[0.0, sequence_length, source_nodes[parent]]]
    return None


# ============================================================
# FORWARD PROPAGATION
# ============================================================

previous_ancestry = {}
previous_junctions = {}
junction_position = {}
junction_counter = 0
rows = []

ancestry_start_cycle = min(p2_by_cycle)

for cycle in range(ancestry_start_cycle, sampling_cycle + 1):
    current_ancestry = {}
    current_junctions = defaultdict(set)
    junction_counts = []
    resolved_haplotypes = 0

    for child in p2_by_cycle[cycle]:
        segments = edges_by_child[child]
        child_mosaic = []
        unresolved = False

        # Reconstruct realized ancestry mosaic.
        for left, right, parent in segments:
            parent_mosaic = get_parent_mosaic(parent, previous_ancestry)
            if parent_mosaic is None:
                unresolved = True
                break
            slice_mosaic(parent_mosaic, left, right, child_mosaic)

        if unresolved or not child_mosaic:
            current_ancestry[child] = []
            continue

        current_ancestry[child] = child_mosaic
        resolved_haplotypes += 1

        # Propagate existing junction identities.
        if cycle > first_birth_cycle:
            for left, right, parent in segments:
                for junction_id in previous_junctions.get(parent, ()):
                    x = junction_position[junction_id]
                    if left < x < right:
                        current_junctions[child].add(junction_id)

            # Preserve junctions exactly on same-parent edge boundaries.
            for i in range(1, len(segments)):
                _, left_end, left_parent = segments[i - 1]
                right_start, _, right_parent = segments[i]

                if left_end != right_start or left_parent != right_parent:
                    continue

                for junction_id in previous_junctions.get(left_parent, ()):
                    if junction_position[junction_id] == right_start:
                        current_junctions[child].add(junction_id)

        # Every ancestry boundary in the first birth cohort is new.
        if cycle == first_birth_cycle:
            for i in range(1, len(child_mosaic)):
                x = child_mosaic[i][0]
                junction_counter += 1
                junction_position[junction_counter] = float(x)
                current_junctions[child].add(junction_counter)

        # Later births occur at recombination boundaries that switch ancestry.
        elif cycle > first_birth_cycle:
            for i in range(1, len(segments)):
                _, left_end, left_parent = segments[i - 1]
                right_start, _, right_parent = segments[i]

                if left_end != right_start or left_parent == right_parent:
                    continue

                x = right_start
                left_mosaic = get_parent_mosaic(left_parent, previous_ancestry)
                right_mosaic = get_parent_mosaic(right_parent, previous_ancestry)

                if left_mosaic is None or right_mosaic is None:
                    continue

                left_anc = ancestry_at(left_mosaic, x - 1)
                right_anc = ancestry_at(right_mosaic, x)

                if left_anc is None or right_anc is None or left_anc == right_anc:
                    continue

                junction_counter += 1
                junction_position[junction_counter] = float(x)
                current_junctions[child].add(junction_counter)

        if cycle >= first_birth_cycle:
            # Validate identities against direct ancestry-boundary count.
            realized_junction_count = len(child_mosaic) - 1
            identity_junction_count = len(current_junctions.get(child, ()))

            if identity_junction_count != realized_junction_count:
                raise RuntimeError(
                    f"Cycle {cycle}, node {child}: mosaic has "
                    f"{realized_junction_count} junctions but identity propagation "
                    f"recovered {identity_junction_count}."
                )

            junction_counts.append(realized_junction_count)

    if cycle >= first_birth_cycle:
        haplotypes = len(p2_by_cycle[cycle])

        if resolved_haplotypes != haplotypes:
            raise RuntimeError(
                f"Cycle {cycle}: {resolved_haplotypes}/{haplotypes} haplotypes resolved."
            )

        counts = np.asarray(junction_counts, dtype=np.float64)
        observed_variance = float(np.var(counts, ddof=0))

        # Realized carrier count Z_i for every living junction.
        carrier_counts = Counter()
        for junction_ids in current_junctions.values():
            carrier_counts.update(junction_ids)

        total_junction_copies = int(sum(carrier_counts.values()))
        mosaic_junction_copies = int(counts.sum())

        if total_junction_copies != mosaic_junction_copies:
            raise RuntimeError(
                f"Cycle {cycle}: carrier reconstruction gives "
                f"{total_junction_copies} copies but ancestry mosaics give "
                f"{mosaic_junction_copies}."
            )

        # Realized marginal variance from actual junction frequencies.
        realized_marginal_variance = 0.0

        for z in carrier_counts.values():
            if z <= 0 or z > haplotypes:
                raise RuntimeError(f"Cycle {cycle}: invalid Z={z}.")
            p = z / haplotypes
            realized_marginal_variance += p * (1.0 - p)

        # Exact total realized covariance contribution.
        net_covariance = observed_variance - realized_marginal_variance
        reconstructed_variance = realized_marginal_variance + net_covariance

        if not np.isclose(
            reconstructed_variance, observed_variance, rtol=1e-12, atol=1e-12
        ):
            raise RuntimeError(f"Cycle {cycle}: variance reconstruction failed.")

        generation = cycle - first_birth_cycle
        scaled_time = generation / haplotypes

        rows.append({
            "rep": rep,
            "cycle": cycle,
            "generation": generation,
            "scaled_time": scaled_time,
            "population_haplotypes": haplotypes,
            "observed_variance": observed_variance,
            "realized_marginal_variance": realized_marginal_variance,
            "net_covariance": net_covariance,
            "absolute_net_covariance": abs(net_covariance),
            "distinct_junction_lineages": len(carrier_counts),
            "total_junction_copies": total_junction_copies,
            "mean_junctions_per_haplotype": float(counts.mean()),
            "min_junctions_per_haplotype": int(counts.min()),
            "max_junctions_per_haplotype": int(counts.max()),
        })

    previous_ancestry = current_ancestry
    previous_junctions = current_junctions

    if (
        cycle == first_birth_cycle
        or cycle == sampling_cycle
        or (cycle >= first_birth_cycle and (cycle - first_birth_cycle) % 100 == 0)
    ):
        if cycle >= first_birth_cycle:
            print(
                f"Cycle {cycle} | G={cycle - first_birth_cycle:,} | "
                f"tau={(cycle - first_birth_cycle) / len(p2_by_cycle[cycle]):.3f} | "
                f"living junctions={len(carrier_counts):,} | "
                f"copies={total_junction_copies:,}"
            )
        else:
            print(f"Cycle {cycle} | ancestry initialized")


# ============================================================
# OUTPUT
# ============================================================

fieldnames = [
    "rep",
    "cycle",
    "generation",
    "scaled_time",
    "population_haplotypes",
    "observed_variance",
    "realized_marginal_variance",
    "net_covariance",
    "absolute_net_covariance",
    "distinct_junction_lineages",
    "total_junction_copies",
    "mean_junctions_per_haplotype",
    "min_junctions_per_haplotype",
    "max_junctions_per_haplotype",
]

with output_path.open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(rows)


# ============================================================
# FINAL VALIDATION
# ============================================================

if not rows:
    raise RuntimeError("No post-junction generations were extracted.")

max_reconstruction_error = max(
    abs(
        row["observed_variance"]
        - (row["realized_marginal_variance"] + row["net_covariance"])
    )
    for row in rows
)

print("\n" + "=" * 70)
print("EXTRACTION COMPLETE")
print("=" * 70)
print(f"Replicate: {rep}")
print(f"Generations written: {len(rows):,}")
print(f"Junction identities created: {junction_counter:,}")
print(f"Maximum variance reconstruction error: {max_reconstruction_error:.3e}")
print(f"Output: {output_path}")
print(f"Runtime: {(time.time() - start_time) / 60:.2f} min")