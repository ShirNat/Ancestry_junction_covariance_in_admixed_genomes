#!/usr/bin/env python3
import argparse
import csv
import resource
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
import pandas as pd
import tskit
from junction_utils import population_moments


# ARGUMENTS
parser = argparse.ArgumentParser(description=("Extract ancestry-junction births, lineage trajectories, and summary stats from a tree sequence with historical admixed individuals remembered."))

parser.add_argument("--trees", required=True, help=".trees file containing remembered individuals.")
parser.add_argument("--outdir", required=True, help="Directory for extracted output tables.")
# Converts backward-time tskit node times to forward-time cycles (cycle = sampling_cycle - node.time)
parser.add_argument("--sampling-cycle", required=True, type=int, help="Cycle represented by time 0.")
# Cycle right before admixture - remembered individuals here define ancestry state of tracts
parser.add_argument("--source-cycle", required=True, type=int, help="Cycle at which source individuals were remembered.")
parser.add_argument("--first-birth-cycle", required=True, type=int, help="First cycle in which ancestry junctions can occur.")
parser.add_argument("--admixed-pop", default=2, type=int, help="Population ID of the admixed population. Default: 2.")
parser.add_argument("--source-pops", nargs=2, default=[0, 1], type=int, help="Population IDs corresponding to ancestry 0 and 1.")
parser.add_argument("--rep", default=1, type=int, help="Replicate identifier.")
parser.add_argument("--variance-only", action="store_true", help=("Write ancestry and junction-count variance tables, then stop before junction-lineage propagation."),)
  
args = parser.parse_args()


# PATHS
tree_path = Path(args.trees)
outdir = Path(args.outdir)
outdir.mkdir(parents=True, exist_ok=True)


# CHECKPOINT HELPERS
# Tracks runtime
start_total = time.time()
last_profile_time = start_total

def format_duration(seconds):
    seconds = max(0, int(seconds))
    hours, remainder = divmod(seconds, 3600)
    minutes, seconds = divmod(remainder, 60)
    if hours > 0:
        return f"{hours}h " f"{minutes}m " f"{seconds}s"
    if minutes > 0:
        return f"{minutes}m " f"{seconds}s"
    return f"{seconds}s"

def estimate_time_remaining(stage_start_time, completed_generations, total_generations):
    if completed_generations <= 0 or total_generations <= 0:
        return None
    elapsed = time.time() - stage_start_time
    generations_remaining = max(0, total_generations - completed_generations)
    seconds_per_generation = elapsed / completed_generations
    return generations_remaining * seconds_per_generation

# Track memory
def current_rss_gib():
    try:
        with open("/proc/self/status", "r") as handle:
            for line in handle:
                if line.startswith("VmRSS:"):
                    kb = int(line.split()[1])
                    return kb / 1024**2
    except OSError:
        pass
    return float("nan")

def peak_rss_gib():
    kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return kb / 1024**2

# Prints progress at checkpoints
def profile(label, **counts):
    global last_profile_time
    now = time.time()
    print()
    print(f"[PROFILE] {label}")
    print(f"  elapsed_seconds: " f"{now - start_total:.3f}")
    print(f"  stage_seconds: " f"{now - last_profile_time:.3f}")
    print(f"  current_RSS_GiB: " f"{current_rss_gib():.3f}")
    print(f"  peak_RSS_GiB: " f"{peak_rss_gib():.3f}")
    for key, value in counts.items():
        print(f"  {key}: {value}")
    last_profile_time = now


# LOAD TREE SEQUENCE
print(f"Loading {tree_path}...")
ts = tskit.load(tree_path)
sampling_cycle = args.sampling_cycle
source_cycle = args.source_cycle
first_birth_cycle = args.first_birth_cycle
admixed_pop = args.admixed_pop
source_pop_0, source_pop_1 = args.source_pops
rep = args.rep

# Report size of the loaded tree sequence.
print("Loaded.")
print("Nodes:", ts.num_nodes)
print("Individuals:", ts.num_individuals)
print("Edges:", ts.num_edges)
print("Samples:", ts.num_samples)

# Record loading time, memory use, and tree-sequence size.
profile("tree loaded", nodes=ts.num_nodes, edges=ts.num_edges, samples=ts.num_samples)


# NODE IDENTIFIER HELPERS
# Recover the SLiM and tskit individual identifiers associated with a node
def slim_id(node_id):
    metadata = ts.node(node_id).metadata
    if metadata is None:
        return None
    return metadata.get("slim_id")

def individual_id(node_id):
    return ts.node(node_id).individual


# IDENTIFY SOURCE HAPLOTYPES
# Use remembered individuals from generation before admixture to assign starting ancestry states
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
        
print("Remembered source haplotypes:", len(source_nodes))
print("Source ancestry counts:", Counter(source_nodes.values()))


# INDEX ADMIXED HAPLOTYPES BY GENERATION
# Allows ancestry and junction states to be propagated forward one generation at a time.
p2_by_cycle = defaultdict(list)

for u in ts.samples():
    node = ts.node(u)
    if node.population != admixed_pop:
        continue
    cycle = int(sampling_cycle - node.time)
    p2_by_cycle[cycle].append(u)


# INDEX INHERITANCE EDGES BY CHILD
# Groups edges by child haplotype, to propagate ancestry and junctions forward through generations
edges_by_child = defaultdict(list)

for edge in ts.edges():
    edges_by_child[edge.child].append((float(edge.left), float(edge.right), int(edge.parent)))
for child in edges_by_child:
    edges_by_child[child].sort()
    
print("Historical p2 cycles:", min(p2_by_cycle), "through", max(p2_by_cycle))
profile(
    "nodes and edges indexed",
    source_nodes=len(source_nodes),
    p2_cycles=len(p2_by_cycle),
    p2_nodes=sum(len(nodes) for nodes in p2_by_cycle.values()),
    children_with_edges=len(edges_by_child),
    indexed_edges=sum(len(edges) for edges in edges_by_child.values()),
)

# ANCESTRY MOSAIC UTILITIES
# A haplotype's local ancestry is represented as list of tracts stored as [left, right, ancestry].
# Adjacent tracts with the same ancestry are merged, so each boundary between tracts represents an ancestry junction.
def append_ancestry_tract(tracts, left, right, ancestry):
    if right <= left:
        return
    if tracts and tracts[-1][2] == ancestry and tracts[-1][1] == left:
        tracts[-1][1] = right
    else:
        tracts.append([float(left), float(right), int(ancestry)])


# Copy inherited portion of parent's ancestry mosaic into child's
def slice_ancestry_mosaic(mosaic, left, right, output):
    for (tract_left, tract_right, ancestry) in mosaic:
        if tract_right <= left:
            continue
        if tract_left >= right:
            break
        overlap_left = max(left, tract_left)
        overlap_right = min(right, tract_right)
        if overlap_left < overlap_right:
            append_ancestry_tract(output, overlap_left, overlap_right, ancestry)


# Returns ancestry carried by a haplotype at some position x
def ancestry_at_position(mosaic, x):
    for (left, right, ancestry) in mosaic:
        if left <= x and x < right:
            return ancestry
        if left > x:
            break
    return None


# FORWARD ANCESTRY PROPAGATION + BIRTH DETECTION
# Reconstructs ancestry one generation at a time using inheritance edges and ancestry mosaics from prev generation
print("\nPropagating local ancestry " "generation by generation...")
start_ancestry = time.time()
sequence_length = float(ts.sequence_length)

def get_parent_mosaic(parent, previous_p2_ancestry):
    if parent in previous_p2_ancestry:
        return previous_p2_ancestry[parent]
    if parent in source_nodes:
        return [[0.0, sequence_length, source_nodes[parent]]]
    return None

previous_p2_ancestry = {}
birth_records = []
generation_rows = []
observed_variance_by_cycle = {}
observed_junction_copies_by_cycle = {}

# Supplementary ancestry summaries
ancestry_summary_path = outdir / "ancestry_generation_summary.csv"
ancestry_summary_handle = open(ancestry_summary_path, "w", newline="")
ancestry_summary_writer = csv.writer(ancestry_summary_handle)
ancestry_summary_writer.writerow(
    [
        "rep",
        "cycle",
        "generations_since_first_birth",
        "age_at_sampling",
        "haplotypes",
        "resolved_haplotypes",
        "unresolved_haplotypes",
        "total_ancestry_tracts",
        "mean_tracts_per_haplotype",
        "min_tracts_per_haplotype",
        "max_tracts_per_haplotype",
        "ancestry_0_tracts",
        "ancestry_1_tracts",
        "ancestry_0_bp",
        "ancestry_1_bp",
        "ancestry_0_fraction",
        "ancestry_1_fraction",
    ]
)
variance_path = outdir / "haplotype_junction_count_variance.csv"
variance_handle = open(variance_path, "w", newline="")
variance_writer = csv.writer(variance_handle)
variance_writer.writerow(
    [
        "rep",
        "cycle",
        "generations_since_first_birth",
        "age_at_sampling",
        "haplotypes",
        "resolved_haplotypes",
        "unresolved_haplotypes",
        "total_ancestry_tracts",
        "sum_squared_tract_count",
        "mean_tracts_per_haplotype",
        "mean_squared_tract_count",
        "variance_tracts_per_haplotype",
        "total_junctions",
        "sum_squared_junction_count",
        "mean_junctions_per_haplotype",
        "mean_squared_junction_count",
        "variance_junctions_per_haplotype",
        "min_junctions_per_haplotype",
        "max_junctions_per_haplotype",
    ]
)

ancestry_start_cycle = min(p2_by_cycle)
ancestry_total_generations = sampling_cycle - ancestry_start_cycle + 1

for cycle in range(ancestry_start_cycle, sampling_cycle + 1):
    current_p2_ancestry = {}
    births_this_cycle = 0
    candidates_this_cycle = 0
    nonjunctions_this_cycle = 0
    unresolved_this_cycle = 0
    resolved_haplotypes = 0
    unresolved_haplotypes = 0
    total_ancestry_tracts = 0
    sum_squared_tract_count = 0
    total_junctions = 0
    sum_squared_junction_count = 0
    min_tracts_per_haplotype = None
    max_tracts_per_haplotype = 0
    min_junctions_per_haplotype = None
    max_junctions_per_haplotype = 0
    ancestry_0_tracts = 0
    ancestry_1_tracts = 0
    ancestry_0_bp = 0.0
    ancestry_1_bp = 0.0

    # Reconstruct each haplotype's ancestry mosaic from genomic segments inherited from parental haplotypes
    for child in p2_by_cycle[cycle]:
        child_mosaic = []
        segments = edges_by_child[child]
        unresolved_child = False
        
        for (left, right, parent) in segments:
            parent_mosaic = get_parent_mosaic(parent, previous_p2_ancestry)
            if parent_mosaic is None:
                unresolved_child = True
                break
            slice_ancestry_mosaic(parent_mosaic, left, right, child_mosaic)
            
        if unresolved_child:
            unresolved_haplotypes += 1
            current_p2_ancestry[child] = []
            continue
            
        current_p2_ancestry[child] = child_mosaic
        resolved_haplotypes += 1
        tract_count = len(child_mosaic)
        total_ancestry_tracts += tract_count
        sum_squared_tract_count += tract_count * tract_count
        junction_count = max(0, tract_count - 1)
        total_junctions += junction_count
        sum_squared_junction_count += junction_count * junction_count
        
        if min_tracts_per_haplotype is None or tract_count < min_tracts_per_haplotype:
            min_tracts_per_haplotype = tract_count
        if tract_count > max_tracts_per_haplotype:
            max_tracts_per_haplotype = tract_count
        if min_junctions_per_haplotype is None or junction_count < min_junctions_per_haplotype:
            min_junctions_per_haplotype = junction_count
        if junction_count > max_junctions_per_haplotype:
            max_junctions_per_haplotype = junction_count
            
        # Count ancestry tracts and ancestry-covered sequence while the mosaic is already available.
        for tract_left, tract_right, ancestry in child_mosaic:
            tract_length = tract_right - tract_left
            if ancestry == 0:
                ancestry_0_tracts += 1
                ancestry_0_bp += tract_length
            elif ancestry == 1:
                ancestry_1_tracts += 1
                ancestry_1_bp += tract_length

        # In the first generation where ancestry junctions can occur, every ancestry boundary represents a newly formed junction lineage.
        if cycle == first_birth_cycle:
            for i in range(1, len(child_mosaic)):
                x = child_mosaic[i][0]
                births_this_cycle += 1
                birth_records.append(
                    {
                        "rep": rep,
                        "cycle": cycle,
                        "birth_time": sampling_cycle - cycle,
                        "birth_node": child,
                        "birth_slim_id": slim_id(child),
                        "birth_individual_id": individual_id(child),
                        "position": float(x),
                        "ancestry_left": int(child_mosaic[i - 1][2]),
                        "ancestry_right": int(child_mosaic[i][2]),
                        "left_parent": None,
                        "right_parent": None,
                        "left_parent_slim_id": None,
                        "right_parent_slim_id": None,
                    }
                )

        # Later generations have a mix of new and inherited junctions.
        elif cycle > first_birth_cycle:
            # Compare adjacent segments inherited by child
            for i in range(1, len(segments)):
                (left_start, left_end, left_parent) = segments[i - 1]
                (right_start, right_end, right_parent) = segments[i]
                # Contiguous segments only
                if left_end != right_start:
                    continue
                # New junction requires a switch between parental haplotypes.
                if left_parent == right_parent:
                    continue
                candidates_this_cycle += 1
                x = right_start
                # Recover parental ancestry mosaics from left and right
                left_parent_mosaic = get_parent_mosaic(left_parent, previous_p2_ancestry)
                right_parent_mosaic = get_parent_mosaic(right_parent, previous_p2_ancestry)
                if left_parent_mosaic is None or right_parent_mosaic is None:
                    unresolved_this_cycle += 1
                    continue
                # Compare left and right
                left_anc = ancestry_at_position(left_parent_mosaic, x - 1)
                right_anc = ancestry_at_position(right_parent_mosaic, x)
                if left_anc is None or right_anc is None:
                    unresolved_this_cycle += 1
                    continue
                # Parental switch between segments of same ancestry is not an ancestry junction
                if left_anc == right_anc:
                    nonjunctions_this_cycle += 1
                    continue
                # Parental switch between segments of different ancestry is an ancestry junction
                births_this_cycle += 1
                birth_records.append(
                    {
                        "rep": rep,
                        "cycle": cycle,
                        "birth_time": sampling_cycle - cycle,
                        "birth_node": child,
                        "birth_slim_id": slim_id(child),
                        "birth_individual_id": individual_id(child),
                        "position": float(x),
                        "ancestry_left": int(left_anc),
                        "ancestry_right": int(right_anc),
                        "left_parent": left_parent,
                        "right_parent": right_parent,
                        "left_parent_slim_id": slim_id(left_parent),
                        "right_parent_slim_id": slim_id(right_parent),
                    }
                )

    # Saves birth counts for each generation
    if cycle >= first_birth_cycle:
        if cycle == first_birth_cycle:
            generation_rows.append(
                {
                    "rep": rep,
                    "cycle": cycle,
                    "births": births_this_cycle,
                    "candidate_boundaries": births_this_cycle,
                    "nonjunction_boundaries": 0,
                    "unresolved": 0,
                }
            )
        else:
            generation_rows.append(
                {
                    "rep": rep,
                    "cycle": cycle,
                    "births": births_this_cycle,
                    "candidate_boundaries": candidates_this_cycle,
                    "nonjunction_boundaries": nonjunctions_this_cycle,
                    "unresolved": unresolved_this_cycle,
                }
            )

    # Write supplementary ancestry summary
    haplotypes_this_cycle = len(p2_by_cycle[cycle])
    mean_tracts_per_haplotype = total_ancestry_tracts / resolved_haplotypes if resolved_haplotypes > 0 else 0.0
    total_resolved_bp = ancestry_0_bp + ancestry_1_bp
    ancestry_0_fraction = ancestry_0_bp / total_resolved_bp if total_resolved_bp > 0 else 0.0
    ancestry_1_fraction = ancestry_1_bp / total_resolved_bp if total_resolved_bp > 0 else 0.0
    ancestry_summary_writer.writerow(
        [
            rep,
            cycle,
            cycle - first_birth_cycle,
            sampling_cycle - cycle,
            haplotypes_this_cycle,
            resolved_haplotypes,
            unresolved_haplotypes,
            total_ancestry_tracts,
            mean_tracts_per_haplotype,
            (min_tracts_per_haplotype if min_tracts_per_haplotype is not None else 0),
            max_tracts_per_haplotype,
            ancestry_0_tracts,
            ancestry_1_tracts,
            ancestry_0_bp,
            ancestry_1_bp,
            ancestry_0_fraction,
            ancestry_1_fraction,
        ]
    )
    (mean_tracts_per_haplotype, mean_squared_tract_count, variance_tracts_per_haplotype) = population_moments(
        resolved_haplotypes, total_ancestry_tracts, sum_squared_tract_count
    )
    (mean_junctions_per_haplotype, mean_squared_junction_count, variance_junctions_per_haplotype) = population_moments(
        resolved_haplotypes, total_junctions, sum_squared_junction_count
    )
    observed_variance_by_cycle[cycle] = variance_junctions_per_haplotype
    observed_junction_copies_by_cycle[cycle] = total_junctions
    expected_total_junctions = total_ancestry_tracts - resolved_haplotypes
    expected_squared_junctions = sum_squared_tract_count - 2 * total_ancestry_tracts + resolved_haplotypes
    if total_junctions != expected_total_junctions or sum_squared_junction_count != expected_squared_junctions:
        raise RuntimeError(f"Cycle {cycle}: tract and junction moments do not satisfy J = T - 1.")
    variance_writer.writerow(
        [
            rep,
            cycle,
            cycle - first_birth_cycle,
            sampling_cycle - cycle,
            haplotypes_this_cycle,
            resolved_haplotypes,
            unresolved_haplotypes,
            total_ancestry_tracts,
            sum_squared_tract_count,
            mean_tracts_per_haplotype,
            mean_squared_tract_count,
            variance_tracts_per_haplotype,
            total_junctions,
            sum_squared_junction_count,
            mean_junctions_per_haplotype,
            mean_squared_junction_count,
            variance_junctions_per_haplotype,
            min_junctions_per_haplotype or 0,
            max_junctions_per_haplotype,
        ]
    )

    # Report progress every 100 generations
    if cycle == first_birth_cycle or cycle == sampling_cycle or (cycle - ancestry_start_cycle) % 100 == 0:
        # Estimate remaining ancestry-propagation time
        completed_generations = cycle - ancestry_start_cycle + 1
        ancestry_eta_seconds = estimate_time_remaining(start_ancestry, completed_generations, ancestry_total_generations)
        ancestry_estimated_finish = time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(time.time() + ancestry_eta_seconds))
        profile(
            f"ancestry propagation cycle {cycle}",
            current_haplotypes=len(current_p2_ancestry),
            current_ancestry_tracts=total_ancestry_tracts,
            births_so_far=len(birth_records),
            generations_completed=(f"{completed_generations}/" f"{ancestry_total_generations}"),
            estimated_time_remaining=format_duration(ancestry_eta_seconds),
            estimated_finish_time=ancestry_estimated_finish,
        )

    # Advance one generation
    # Assigns ancestry mosaic from current generation as parental mosaic for next
    previous_p2_ancestry = current_p2_ancestry
    
ancestry_summary_handle.close()
variance_handle.close()
ancestry_propagation_runtime = time.time() - start_ancestry

print()
print("Generation-wise ancestry propagation " "and birth detection runtime:", round(ancestry_propagation_runtime, 3), "seconds")
profile(
    "ancestry propagation and birth detection complete",
    birth_records=len(birth_records),
    final_generation_haplotypes=len(previous_p2_ancestry),
    final_generation_tracts=total_ancestry_tracts,
)
if args.variance_only:
    print(f"Variance-only extraction complete: {variance_path}")
    raise SystemExit(0)


# JUNCTION BIRTH TABLE
junction_births = pd.DataFrame(birth_records)
junction_births.insert(0, "junction_id", [f"R{rep}_J{i:07d}" for i in range(1, len(junction_births) + 1)])
junction_births["birth_age_at_sampling"] = sampling_cycle - junction_births["cycle"]
print("Total junction births:", len(junction_births))


# FORWARD JUNCTION PROPAGATION
# Follow each junction lineage forward from its birth and calculate Z in each subsequent generation.
print("\nPropagating junction lineages " "generation by generation...")
start_propagation = time.time()


# JUNCTION LOOKUPS
# Organize the junction birth information into fast lookups so we can use it later
junction_position = {row.junction_id: float(row.position) for row in junction_births.itertuples(index=False)}
junction_birth_cycle = {row.junction_id: int(row.cycle) for row in junction_births.itertuples(index=False)}
births_by_cycle = defaultdict(list)
for row in junction_births.itertuples(index=False):
    births_by_cycle[int(row.cycle)].append((row.junction_id, int(row.birth_node), float(row.position)))


# RUNNING LINEAGE STATISTICS
lineage_stats = {}

for row in junction_births.itertuples(index=False):
    lineage_stats[row.junction_id] = {
        "max_Z": 0,
        "age_at_max_Z": None,
        "cycle_at_max_Z": None,
        "cumulative_copy_time": 0,
        "extinct": False,
        "extinction_age": None,
        "extinction_cycle": None,
        "survived_to_sampling": False,
        "sampling_Z": 0,
    }


# STREAMING OUTPUT PATHS
trajectory_path = outdir / "junction_trajectories.csv"


# OPEN STREAMING OUTPUTS
# Files that are written continuously during junction propagation
# Preserves the complete Z info and age history of every junction lineage.
trajectory_handle = open(trajectory_path, "w", newline="")
trajectory_writer = csv.writer(trajectory_handle)
trajectory_writer.writerow(["rep", "junction_id", "birth_cycle", "cycle", "age", "position", "Z", "alive"])


# SUPPLEMENTARY JUNCTION OUTPUTS
# These files retain generation-level and event-level info
junction_generation_path = outdir / "junction_generation_details.csv"
junction_generation_handle = open(junction_generation_path, "w", newline="")
junction_generation_writer = csv.writer(junction_generation_handle)
junction_generation_writer.writerow(
    [
        "rep",
        "cycle",
        "generations_since_first_birth",
        "age_at_sampling",
        "births",
        "extinctions",
        "living_lineages",
        "total_junction_copies",
        "singleton_lineages",
        "multicopy_lineages",
        "mean_Z",
        "variance_Z",
        "min_Z",
        "max_Z",
        "mean_lineage_age",
        "variance_lineage_age",
        "min_lineage_age",
        "max_lineage_age",
        "copy_weighted_mean_age",
        "copy_weighted_variance_age",
        "observed_junction_variance",
        "realized_marginal_variance",
        "net_covariance",
    ]
)
junction_events_path = outdir / "junction_events.csv"
junction_events_handle = open(junction_events_path, "w", newline="")
junction_events_writer = csv.writer(junction_events_handle)
junction_events_writer.writerow(["rep", "junction_id", "event", "cycle", "age", "birth_cycle", "position", "Z"])


# CURRENT PROPAGATION STATE
# Track the junctions carried in the current generation and lineages that remain alive.
carriers_by_node = {}
living_junctions = set()
trajectory_row_count = 0


# RUNNING GENERATION STATISTICS
# Store the junction stats calculated at each generation
generation_extra_by_cycle = {}


# PROPAGATE JUNCTIONS
# Move existing junction lineages forward one generation
junction_total_generations = sampling_cycle - first_birth_cycle + 1

try:
    for cycle in range(first_birth_cycle, sampling_cycle + 1):
        current_carriers_by_node = defaultdict(set)
        # Transmission begins at generation after first birth cohort
        if cycle > first_birth_cycle:
            for child in p2_by_cycle[cycle]:
                segments = edges_by_child[child]
                if not segments:
                    continue
                child_junctions = set()
                # A parental junction inherited when its position falls inside sequence transmitted from that parental haplotype
                for (left, right, parent) in segments:
                    parent_junctions = carriers_by_node.get(parent)
                    if not parent_junctions:
                        continue
                    for junction_id in parent_junctions:
                        x = junction_position[junction_id]
                        if left < x < right:
                            child_junctions.add(junction_id)
                # A junction exactly on an edge boundary is inherited when sequence on both sides comes from the same parental haplotype
                for i in range(1, len(segments)):
                    (left_start, left_end, left_parent) = segments[i - 1]
                    (right_start, right_end, right_parent) = segments[i]
                    if left_end != right_start:
                        continue
                    if left_parent != right_parent:
                        continue
                    x = right_start
                    parent_junctions = carriers_by_node.get(left_parent)
                    if not parent_junctions:
                        continue
                    for junction_id in parent_junctions:
                        if junction_position[junction_id] == x:
                            child_junctions.add(junction_id)
                if child_junctions:
                    current_carriers_by_node[child] = child_junctions

        # Introduce junctions born in the current generation
        # New lineages always begin on one haplotype
        for (junction_id, birth_node, position) in births_by_cycle.get(cycle, []):
            # Add the new junction to its founding haplotype
            current_carriers_by_node[birth_node].add(junction_id)
            # Begin tracking this junction as a living lineage
            living_junctions.add(junction_id)
            # Record the birth in the supplementary event file
            junction_events_writer.writerow([rep, junction_id, "birth", cycle, 0, cycle, position, 1])

        carriers_by_junction = defaultdict(list)
        for (node, junction_ids) in current_carriers_by_node.items():
            for junction_id in junction_ids:
                carriers_by_junction[junction_id].append(node)

        # Initialize summaries of junction copy number and age
        distinct_lineages_present = 0
        total_junction_copies = 0
        max_Z_this_cycle = 0
        realized_marginal_variance = 0.0
        # Additional summaries of the Z distribution
        extinctions_this_cycle = 0
        singleton_lineages = 0
        multicopy_lineages = 0
        sum_Z_squared = 0
        min_Z_this_cycle = None
        # Age summaries in which each living junction lineage contributes once
        sum_lineage_age = 0
        sum_lineage_age_squared = 0
        min_lineage_age = None
        max_lineage_age = None
        # Age summaries weighted by Z, so junctions contribute according to the number of copies present
        copy_weighted_age_sum = 0
        copy_weighted_age_squared_sum = 0

        # Calculate current Z and age
        # Junctions with Z > 0 will be carried into next generation
        next_living_junctions = set()
        for junction_id in living_junctions:
            birth_cycle = junction_birth_cycle[junction_id]
            x = junction_position[junction_id]
            # Haplotypes carrying junction in current generation
            carrier_nodes = carriers_by_junction.get(junction_id, [])
            Z = len(carrier_nodes)
            age = cycle - birth_cycle

            trajectory_writer.writerow([rep, junction_id, birth_cycle, cycle, age, x, Z, Z > 0])
            trajectory_row_count += 1
            
            # Update stats for this junction as each new Z is calculated.
            stats = lineage_stats[junction_id]
            stats["cumulative_copy_time"] += Z
            if stats["age_at_max_Z"] is None or Z > stats["max_Z"]:
                stats["max_Z"] = Z
                stats["age_at_max_Z"] = age
                stats["cycle_at_max_Z"] = cycle

            # Update generation summary
            if Z > 0:
                distinct_lineages_present += 1
                total_junction_copies += Z
                sum_Z_squared += Z * Z
                p = Z / len(p2_by_cycle[cycle])
                realized_marginal_variance += p * (1.0 - p)
                if Z == 1:
                    singleton_lineages += 1
                else:
                    multicopy_lineages += 1
                if min_Z_this_cycle is None or Z < min_Z_this_cycle:
                    min_Z_this_cycle = Z
                if Z > max_Z_this_cycle:
                    max_Z_this_cycle = Z
                sum_lineage_age += age
                sum_lineage_age_squared += age * age
                if min_lineage_age is None or age < min_lineage_age:
                    min_lineage_age = age
                if max_lineage_age is None or age > max_lineage_age:
                    max_lineage_age = age
                copy_weighted_age_sum += age * Z
                copy_weighted_age_squared_sum += age * age * Z

            # Survival/ extinction
            if Z > 0:
                next_living_junctions.add(junction_id)
                if cycle == sampling_cycle:
                    stats["survived_to_sampling"] = True
                    stats["sampling_Z"] = Z
                    junction_events_writer.writerow([rep, junction_id, "sampling", cycle, age, birth_cycle, x, Z])
            else:
                extinctions_this_cycle += 1
                junction_events_writer.writerow([rep, junction_id, "extinction", cycle, age, birth_cycle, x, 0])
                stats["extinct"] = True
                stats["extinction_age"] = age
                stats["extinction_cycle"] = cycle

        # Validate lineage copies against ancestry mosaics.
        if total_junction_copies != observed_junction_copies_by_cycle[cycle]:
            raise RuntimeError(
                f"Cycle {cycle}: lineage propagation gives "
                f"{total_junction_copies} junction copies but ancestry mosaics give "
                f"{observed_junction_copies_by_cycle[cycle]}."
            )
        observed_variance = observed_variance_by_cycle[cycle]
        net_covariance = observed_variance - realized_marginal_variance
        
        # Finish generation summary
        if distinct_lineages_present > 0:
            mean_Z_among_survivors = total_junction_copies / distinct_lineages_present
        else:
            mean_Z_among_survivors = 0.0
        if distinct_lineages_present > 0:
            variance_Z = max(0.0, sum_Z_squared / distinct_lineages_present - mean_Z_among_survivors**2)
            mean_lineage_age = sum_lineage_age / distinct_lineages_present
            variance_lineage_age = max(0.0, sum_lineage_age_squared / distinct_lineages_present - mean_lineage_age**2)
        else:
            variance_Z = 0.0
            mean_lineage_age = 0.0
            variance_lineage_age = 0.0
        if total_junction_copies > 0:
            copy_weighted_mean_age = copy_weighted_age_sum / total_junction_copies
            copy_weighted_variance_age = max(0.0, copy_weighted_age_squared_sum / total_junction_copies - copy_weighted_mean_age**2)
        else:
            copy_weighted_mean_age = 0.0
            copy_weighted_variance_age = 0.0
        junction_generation_writer.writerow(
            [
                rep,
                cycle,
                cycle - first_birth_cycle,
                sampling_cycle - cycle,
                len(births_by_cycle.get(cycle, [])),
                extinctions_this_cycle,
                distinct_lineages_present,
                total_junction_copies,
                singleton_lineages,
                multicopy_lineages,
                mean_Z_among_survivors,
                variance_Z,
                (min_Z_this_cycle if min_Z_this_cycle is not None else 0),
                max_Z_this_cycle,
                mean_lineage_age,
                variance_lineage_age,
                (min_lineage_age if min_lineage_age is not None else 0),
                (max_lineage_age if max_lineage_age is not None else 0),
                copy_weighted_mean_age,
                copy_weighted_variance_age,
                observed_variance,
                realized_marginal_variance,
                net_covariance,
            ]
        )
        generation_extra_by_cycle[cycle] = {
            "distinct_lineages_present": distinct_lineages_present,
            "total_junction_copies": total_junction_copies,
            "mean_Z_among_survivors": mean_Z_among_survivors,
            "max_Z": max_Z_this_cycle,
            "observed_junction_variance": observed_variance,
            "realized_marginal_variance": realized_marginal_variance,
            "net_covariance": net_covariance,
        }

        # Move to next generation
        living_junctions = next_living_junctions
        carriers_by_node = current_carriers_by_node

        # Periodically write output and report runtime, memory use, and progress.
        if cycle == first_birth_cycle or cycle == sampling_cycle or (cycle - first_birth_cycle) % 100 == 0:
            trajectory_handle.flush()
            junction_generation_handle.flush()
            junction_events_handle.flush()
            # Estimate remaining junction-propagation time
            completed_generations = cycle - first_birth_cycle + 1
            junction_eta_seconds = estimate_time_remaining(start_propagation, completed_generations, junction_total_generations)
            junction_estimated_finish = time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(time.time() + junction_eta_seconds))
            profile(
                f"junction propagation cycle {cycle}",
                living_junctions=len(living_junctions),
                current_carrier_nodes=len(carriers_by_node),
                trajectory_rows_written=trajectory_row_count,
                generations_completed=(f"{completed_generations}/" f"{junction_total_generations}"),
                estimated_time_remaining=format_duration(junction_eta_seconds),
                estimated_finish_time=junction_estimated_finish,
            )
finally:
    trajectory_handle.close()
    junction_generation_handle.close()
    junction_events_handle.close()
propagation_runtime = time.time() - start_propagation
print("Generation-wise lineage propagation runtime:", round(propagation_runtime, 3), "seconds")
profile("junction propagation complete", living_junctions=len(living_junctions), trajectory_rows_written=trajectory_row_count)


# BUILD FINAL JUNCTION-LINEAGE SUMMARIES
print("\nBuilding final per-junction summaries...")
start_lineage_summary = time.time()
lineage_records = []
lineage_detail_records = []

for birth in junction_births.itertuples(index=False):
    junction_id = birth.junction_id
    stats = lineage_stats[junction_id]
    age_at_sampling = int(birth.birth_age_at_sampling)
    # Determine the final age observed for this lineage.
    if stats["extinct"]:
        final_observed_age = int(stats["extinction_age"])
        last_age_alive = final_observed_age - 1
    else:
        final_observed_age = age_at_sampling
        last_age_alive = age_at_sampling
    lineage_records.append(
        {
            "rep": rep,
            "junction_id": junction_id,
            "birth_cycle": int(birth.cycle),
            "birth_age_at_sampling": age_at_sampling,
            "birth_node": int(birth.birth_node),
            "birth_slim_id": birth.birth_slim_id,
            "birth_individual_id": birth.birth_individual_id,
            "position": float(birth.position),
            "ancestry_left": int(birth.ancestry_left),
            "ancestry_right": int(birth.ancestry_right),
            "max_Z": int(stats["max_Z"]),
            "age_at_max_Z": int(stats["age_at_max_Z"]),
            "cycle_at_max_Z": int(stats["cycle_at_max_Z"]),
            "cumulative_copy_time": int(stats["cumulative_copy_time"]),
            "extinct": bool(stats["extinct"]),
            "extinction_age": stats["extinction_age"],
            "extinction_cycle": stats["extinction_cycle"],
            "survived_to_sampling": bool(stats["survived_to_sampling"]),
            "sampling_Z": int(stats["sampling_Z"]),
        }
    )
    lineage_detail_records.append(
        {
            "rep": rep,
            "junction_id": junction_id,
            "birth_cycle": int(birth.cycle),
            "position": float(birth.position),
            # Number of generations between birth and sampling
            "birth_age_at_sampling": age_at_sampling,
            "extinct": bool(stats["extinct"]),
            # First age and cycle at which Z reaches 0
            "extinction_age": stats["extinction_age"],
            "extinction_cycle": stats["extinction_cycle"],
            # Last age at which the junction has Z > 0
            "last_age_alive": last_age_alive,
            # Last age represented in the observed trajectory
            # For extinct lineages this includes the Z = 0 row
            "final_observed_age": final_observed_age,
            "survived_to_sampling": bool(stats["survived_to_sampling"]),
            "sampling_Z": int(stats["sampling_Z"]),
            "max_Z": int(stats["max_Z"]),
            "age_at_max_Z": int(stats["age_at_max_Z"]),
            "cycle_at_max_Z": int(stats["cycle_at_max_Z"]),
            "cumulative_copy_time": int(stats["cumulative_copy_time"]),
        }
    )
junction_lineages = pd.DataFrame(lineage_records)
junction_lineage_details = pd.DataFrame(lineage_detail_records)
lineage_summary_runtime = time.time() - start_lineage_summary
profile("lineage summaries complete", lineage_rows=len(junction_lineages))

sampling_junctions = junction_lineages[junction_lineages["survived_to_sampling"]].copy()
sampling_junctions["age"] = sampling_cycle - sampling_junctions["birth_cycle"]


# GENERATION SUMMARY
# Combine junction-birth stats with the population-level junction stats calculated during propagation
generation_summary = pd.DataFrame(generation_rows)
generation_extra = pd.DataFrame(
    [{"cycle": cycle, **generation_extra_by_cycle[cycle]} for cycle in range(first_birth_cycle, sampling_cycle + 1)]
)
generation_summary = generation_summary.merge(generation_extra, on="cycle", how="left")


# FINAL SAMPLING COUNTS
propagated_final_copy_count = int(junction_lineages["sampling_Z"].sum())
propagated_surviving_count = int(junction_lineages["survived_to_sampling"].sum())


# UNRESOLVED BIRTH EVENTS
unresolved_birth_events = int(generation_summary["unresolved"].sum())


# WRITE REMAINING OUTPUTS
# Trajectories were already streamed during propagation.
print("\nWriting remaining outputs...")
junction_births.to_csv(outdir / "junction_births.csv", index=False)
junction_lineages.to_csv(outdir / "junction_lineages.csv", index=False)
generation_summary.to_csv(outdir / "generation_summary.csv", index=False)
junction_lineage_details.to_csv(outdir / "junction_lineage_details.csv", index=False)
sampling_junctions.to_csv(outdir / "sampling_junctions.csv", index=False)
profile("outputs written", junction_birth_rows=len(junction_births), trajectory_rows=trajectory_row_count, lineage_rows=len(junction_lineages))

# FILE SIZES
file_sizes = {}
for path in sorted(outdir.iterdir()):
    if path.is_file():
        size_mb = path.stat().st_size / 1024**2
        file_sizes[path.name] = size_mb


# FINAL REPORT
total_runtime = time.time() - start_total
print()
print("========================================")
print("EXTRACTION COMPLETE")
print("========================================")
print("Total junction births:", len(junction_births))
print("Trajectory rows:", trajectory_row_count)
print("Distinct surviving lineages:", propagated_surviving_count)
print("Sampling junction copies:", propagated_final_copy_count)
print("Unresolved birth events:", unresolved_birth_events)
print()
print("Timing summary:")
print(f"  ancestry propagation + birth detection: " f"{ancestry_propagation_runtime:.3f} s")
print(f"  junction propagation: " f"{propagation_runtime:.3f} s")
print(f"  lineage summaries: " f"{lineage_summary_runtime:.3f} s")
print()
print("Memory summary:")
print(f"  current RSS: " f"{current_rss_gib():.3f} GiB")
print(f"  peak RSS: " f"{peak_rss_gib():.3f} GiB")
print()
print("Output file sizes:")
for (filename, size_mb) in file_sizes.items():
    print(f"  {filename}: " f"{size_mb:.3f} MB")
print("\nTotal extraction runtime:", f"{total_runtime:.2f} seconds")
print("\nOutput directory:", outdir)