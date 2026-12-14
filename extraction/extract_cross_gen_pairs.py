#!/usr/bin/env python3
import argparse
import csv
import hashlib
import json
import math
import random
import statistics
import sys
import tempfile
import time
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path
from junction_utils import numeric_bin, propagate_junctions


# OUTPUT FIELDS
DISTANCE_EDGES_MB = (0.0, 5.0, 10.0, 25.0, 50.0, 100.0, 150.0, 250.0)
DISTANCE_LABELS = ("0-5", "5-10", "10-25", "25-50", "50-100", "100-150", "150-250")
BIRTH_GAP_EDGES = (0, 5, 10, 25, 50, 100, 250, 500, 1000, 2000)
BIRTH_GAP_LABELS = ("1-5", "6-10", "11-25", "26-50", "51-100", "101-250", "251-500", "501-1000", "1001-2000")
BREAKDOWNS = {"total": (), "distance": ("distance_bin",), "birth_gap": ("birth_gap_bin",), "distance_birth_gap": ("distance_bin", "birth_gap_bin")}
PAIR_FIELDS = [
    "rep",
    "pair_id",
    "older_junction_id",
    "younger_junction_id",
    "older_birth_cycle",
    "younger_birth_cycle",
    "birth_node",
    "older_position",
    "younger_position",
    "distance_bp",
    "distance_mb",
    "distance_bin",
    "older_age_at_younger_birth",
    "birth_gap_bin",
    "older_Z_at_younger_birth",
    "population_haplotypes",
    "D_initial",
    "stratum_total_positive_pairs",
    "stratum_sampled_pairs",
    "sampling_weight",
]
FOCAL_FIELDS = [
    "rep",
    "pair_id",
    "older_junction_id",
    "younger_junction_id",
    "older_birth_cycle",
    "younger_birth_cycle",
    "follow_age",
    "observation_cycle",
    "distance_mb",
    "distance_bin",
    "older_age_at_younger_birth",
    "birth_gap_bin",
    "population_haplotypes",
    "D_initial",
    "sampling_weight",
    "Z_older",
    "Z_younger",
    "Z_joint",
    "D",
    "pair_relative_covariance",
    "weighted_D_initial",
    "weighted_D",
]
STRATA_FIELDS = [
    "rep",
    "younger_birth_cycle",
    "distance_bin",
    "birth_gap_bin",
    "positive_initial_covariance_pairs",
    "zero_initial_covariance_pairs",
    "sampled_pairs",
    "sampling_weight",
    "sum_sampling_weights",
]
CYCLE_FIELDS = [
    "rep",
    "observation_cycle",
    "cycle",
    "generations_since_first_birth",
    "population_haplotypes",
    "n_formed_sampled_pairs",
    "estimated_pair_count",
    "sum_sampling_weights",
    "weighted_D",
    "twice_weighted_D",
]
AGE_FIELDS = [
    "rep",
    "follow_age",
    "distance_bin",
    "n_sampled_pairs",
    "median_distance_mb",
    "estimated_pair_count",
    "sum_sampling_weights",
    "weighted_D_initial",
    "weighted_D",
    "relative_covariance_contribution",
    "N_e",
]
FILENAMES = {
    "pairs": "sampled_cross_generation_junction_pairs.csv",
    "strata": "cross_generation_pair_strata.csv",
    "focal": "cross_generation_pair_covariance.csv",
    "age": "cross_generation_covariance_summary.csv",
    **{k: f"cross_generation_{k}_by_cycle.csv" for k in BREAKDOWNS},
    "manifest": "cross_generation_extraction_manifest.json",
}
PLAN_FILENAMES = {
    "plan": "cross_generation_sampling_plan.csv",
    "manifest": "cross_generation_sampling_plan_manifest.json",
}
PLAN_FIELDS = ["rep", "sample_per_cohort_stratum", "eligible_positive_pairs", "cohort_aware_strata", "positive_cohort_aware_strata", "retained_pairs", "retained_fraction"]


# ARGUMENTS
# Parse and validate options for the cohort-aware sampling design.
def parse_args(argv=None):
    p = argparse.ArgumentParser(description="Extract cross-generation junction pairs with the cohort-aware sampling design.", formatter_class=argparse.RawDescriptionHelpFormatter)
    
    p.add_argument("--self-test", action="store_true")
    for name in ("trees", "births", "outdir"):
        p.add_argument("--" + name)
    for name in ("sampling-cycle", "first-birth-cycle"):
        p.add_argument("--" + name, type=int)
    p.add_argument("--admixed-pop", type=int, default=2)
    p.add_argument("--rep", type=int, default=1)
    p.add_argument("--sample-per-stratum", "--sample-per-cohort-stratum", dest="sample_per_stratum", type=int, default=50, help="Uniform reservoir cap per younger birth cycle x distance x birth-gap stratum (default: 50).")
    p.add_argument("--write-focal-pairs", action="store_true", help="Opt in to the potentially huge focal pair-age CSV (default: off).")
    p.add_argument("--sampling-plan-only", action="store_true", help="Count eligible strata only; skip reservoirs and Pass 2.")
    p.add_argument("--candidate-caps", default="10,20,50,100,250", help="Comma-separated positive caps for the sampling plan.")
    p.add_argument("--seed", type=int, default=20261015)
    p.add_argument("--focal-ages", default="1,5,10,25,50,100")
    p.add_argument("--progress-every", type=int, default=25)
    p.add_argument("--hash-inputs", action="store_true", help="Also hash complete input files (extra disk read).")
    
    a = p.parse_args(argv)
    
    if a.self_test:
        return a
    for name in ("trees", "births", "outdir", "sampling_cycle", "first_birth_cycle"):
        if getattr(a, name) is None:
            p.error("--" + name.replace("_", "-") + " is required")
    try:
        a.focal_ages = sorted({int(x.strip()) for x in a.focal_ages.split(",") if x.strip()})
    except ValueError:
        p.error("--focal-ages must be comma-separated nonnegative integers")
    if not a.focal_ages or min(a.focal_ages) < 0:
        p.error("--focal-ages must contain nonnegative integers")
    try:
        a.candidate_caps = sorted({int(x.strip()) for x in a.candidate_caps.split(",") if x.strip()})
    except ValueError:
        p.error("--candidate-caps must be comma-separated positive integers")
    if not a.candidate_caps or min(a.candidate_caps) <= 0:
        p.error("--candidate-caps must contain positive integers")
    if a.first_birth_cycle > a.sampling_cycle or min(a.progress_every, a.sample_per_stratum) <= 0:
        p.error("Invalid cycle interval, sampling cap, or progress interval")
    for name in ("trees", "births"):
        if not Path(getattr(a, name)).is_file():
            p.error(name + ": file does not exist")
    return a


# SAMPLING PLAN
# Estimate how many eligible pairs each proposed per-stratum cap would retain.
def sampling_plan(strata, caps, rep):
    counts = [r["positive_initial_covariance_pairs"] for r in strata]
    total = sum(counts)
    positive_strata = sum(n > 0 for n in counts)
    result = []
    for cap in caps:
        retained = sum(min(n, cap) for n in counts)
        result.append(
            dict(
                rep=rep,
                sample_per_cohort_stratum=cap,
                eligible_positive_pairs=total,
                cohort_aware_strata=len(counts),
                positive_cohort_aware_strata=positive_strata,
                retained_pairs=retained,
                retained_fraction=retained / total if total else 0.0,
            )
        )
    return result

def output_filenames(a):
    if a.sampling_plan_only:
        return dict(PLAN_FILENAMES)
    return {k: v for k, v in FILENAMES.items() if k != "focal" or a.write_focal_pairs}


# INPUT PREPARATION
def integer(value, label):
    try:
        return int(value)
    except (TypeError, ValueError):
        raise ValueError(f"{label} must be an integer, got {value!r}") from None

def finite(value, label):
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{label} must be finite")
    return result

# Read a CSV only after confirming that its required columns are present.
def read_csv(path, required):
    with Path(path).open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if not set(required).issubset(reader.fieldnames or []):
            raise ValueError(f"{path}: missing columns {set(required) - set(reader.fieldnames or [])}")
        yield from reader

# Index complete remembered populations and consecutive-generation inheritance edges.
def build_inputs(ts, a):
    populations = defaultdict(set)
    for nid in ts.samples():
        node = ts.node(nid)
        if node.population != a.admixed_pop:
            continue
        cycle = a.sampling_cycle - node.time
        if a.first_birth_cycle <= cycle <= a.sampling_cycle:
            if not math.isfinite(cycle) or cycle != int(cycle):
                raise ValueError("Remembered admixed sample has a noninteger cycle")
            populations[int(cycle)].add(int(nid))
    missing = [c for c in range(a.first_birth_cycle, a.sampling_cycle + 1) if not populations.get(c)]
    if missing:
        raise ValueError(f"Missing remembered admixed haplotypes at cycles {missing[:20]}")
    edges = defaultdict(list)
    for e in ts.edges():
        cycle = a.sampling_cycle - ts.node(e.child).time
        if cycle <= a.first_birth_cycle or e.child not in populations.get(cycle, ()):
            continue
        parent = ts.node(e.parent)
        if a.sampling_cycle - parent.time != cycle - 1:
            raise ValueError(f"Edge to node {e.child} skips a cycle")
        if parent.population == a.admixed_pop and e.parent not in populations[cycle - 1]:
            raise ValueError(f"Admixed parent {e.parent} was not remembered")
        edges[int(e.child)].append((float(e.left), float(e.right), int(e.parent)))
    for segments in edges.values():
        segments.sort()
    return populations, edges

propagate = propagate_junctions

# Calculate marginal counts, their overlap, D, and sampling-weighted D for one pair.
def evaluate(pair, carriers, haplotypes):
    older = carriers.get(pair["older_junction_id"], set())
    younger = carriers.get(pair["younger_junction_id"], set())
    z1, z2 = len(older), len(younger)
    joint = len(older.intersection(younger))
    d = joint / haplotypes - (z1 / haplotypes) * (z2 / haplotypes)
    return z1, z2, joint, d, pair["sampling_weight"] * d

def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()

# Neumaier compensated sum, including mixed-sign covariance terms.
class Sum:
    __slots__ = ("s", "c")

    def __init__(self):
        self.s = self.c = 0.0

    def add(self, x):
        t = self.s + x
        self.c += ((self.s - t) + x) if abs(self.s) >= abs(x) else ((x - t) + self.s)
        self.s = t

    def value(self):
        return self.s + self.c

# Accumulate counts, weights, observed covariance, and initial covariance with compensated sums.
class Bucket:
    __slots__ = ("n", "w", "d", "d0")

    def __init__(self):
        self.n = 0
        self.w, self.d, self.d0 = Sum(), Sum(), Sum()

    def add(self, w, wd, wd0=0.0):
        self.n += 1
        self.w.add(w)
        self.d.add(wd)
        self.d0.add(wd0)

def require_close(actual, expected, label):
    if not math.isclose(actual, expected, rel_tol=1e-10, abs_tol=1e-10):
        raise ValueError(f"{label}: {actual} != {expected}")

# Validate and index every junction birth while preserving opaque string identifiers.
def load_all_births(path, ts, a, populations):
    positions, birth_cycles, births = {}, {}, defaultdict(list)
    for r in read_csv(path, ["junction_id", "cycle", "birth_node", "position"]):
        jid = r["junction_id"].strip()
        if not jid or jid in positions:
            raise ValueError(f"Empty or duplicate junction identity: {jid!r}")
        c = integer(r["cycle"], "birth cycle")
        node = integer(r["birth_node"], "birth node")
        x = finite(r["position"], "position")
        if not a.first_birth_cycle <= c <= a.sampling_cycle:
            raise ValueError(f"Birth {jid} outside requested cycle interval; supply complete matching births/interval")
        if node not in populations[c]:
            raise ValueError(f"Birth {jid} is not a remembered admixed haplotype at cycle {c}")
        if not 0 < x < ts.sequence_length:
            raise ValueError(f"Birth {jid} is not internal to the sequence")
        positions[jid], birth_cycles[jid] = x, c
        births[c].append((jid, node))
    # Explicit ordering makes reservoir results independent of input CSV row order
    # and Python hash randomization. IDs are opaque strings, never rounded floats.
    for rows in births.values():
        rows.sort()
    return positions, birth_cycles, births

def progress(a, phase, cycle, start, detail):
    if (cycle - a.first_birth_cycle) % a.progress_every == 0 or cycle == a.sampling_cycle:
        elapsed = time.monotonic() - start
        done = cycle - a.first_birth_cycle + 1
        remaining = a.sampling_cycle - cycle
        print(f"{phase} cycle {cycle}: {detail}; elapsed={elapsed:.1f}s; " f"phase ETA~{elapsed/done*remaining:.1f}s", flush=True)


# PAIR SAMPLING
# Return the destination slot, or None, with one call per eligible pair.
def reservoir_offer(reservoir, count, cap, rng):
    if count <= cap:
        return len(reservoir)
    slot = rng.randrange(count)
    return slot if slot < cap else None

# Sample positive-initial-covariance pairs within younger-cycle, distance, and birth-gap strata.
def sample_pairs(a, populations, edges, positions, birth_cycles, births, count_only=False):
    start = time.monotonic()
    rng = random.Random(a.seed)
    reservoirs = defaultdict(list)
    positive, zero = defaultdict(int), defaultdict(int)
    previous = {}
    total_positive = total_retained = out_of_bins = 0
    
    for cycle in range(a.first_birth_cycle, a.sampling_cycle + 1):
        current = propagate(cycle, a.first_birth_cycle, populations, edges, previous, positions)
        older_z = defaultdict(int)
        for ids in current.values():
            for jid in ids:
                older_z[jid] += 1
        h = len(populations[cycle])
        # Births are introduced only AFTER all candidates for this cycle are
        # enumerated. Co-born junctions never enter the cross-generation sample.
        
        for younger, node in births.get(cycle, ()):
            for older in sorted(current.get(node, ())):
                old_cycle = birth_cycles[older]
                if old_cycle >= cycle:
                    continue
                distance = abs(positions[younger] - positions[older])
                gap = cycle - old_cycle
                di = numeric_bin(distance / 1e6, DISTANCE_EDGES_MB)
                gi = numeric_bin(gap, BIRTH_GAP_EDGES)
                if di is None or gi is None:
                    out_of_bins += 1
                    continue
                key = (cycle, di, gi)
                # A unique younger identity has one birth carrier, so Z_y=Z_xy=1.
                d0 = (1.0 - older_z[older] / h) / h
                if d0 <= 0.0:
                    zero[key] += 1
                    continue
                positive[key] += 1
                total_positive += 1
                if count_only:
                    continue
                reservoir = reservoirs[key]
                slot = reservoir_offer(reservoir, positive[key], a.sample_per_stratum, rng)
                if slot is None:
                    continue
                record = dict(
                    rep=a.rep,
                    older_junction_id=older,
                    younger_junction_id=younger,
                    older_birth_cycle=old_cycle,
                    younger_birth_cycle=cycle,
                    birth_node=node,
                    older_position=positions[older],
                    younger_position=positions[younger],
                    distance_bp=distance,
                    distance_mb=distance / 1e6,
                    distance_bin=DISTANCE_LABELS[di],
                    older_age_at_younger_birth=gap,
                    birth_gap_bin=BIRTH_GAP_LABELS[gi],
                    older_Z_at_younger_birth=older_z[older],
                    population_haplotypes=h,
                    D_initial=d0,
                )
                if slot == len(reservoir):
                    reservoir.append(record)
                    total_retained += 1
                else:
                    reservoir[slot] = record
                    
        for jid, node in births.get(cycle, ()):
            current[node].add(jid)
            
        previous = current
        progress(a, "Pass 1", cycle, start, f"eligible={total_positive:,}; retained={total_retained:,}; strata={len(set(positive) | set(zero)):,}")
        
    # The final propagation state is no longer needed during sample finalization.
    del previous, current, older_z
    pairs, strata, seen = [], [], set()
    
    for key in sorted(set(positive) | set(zero)):
        cycle, di, gi = key
        records = reservoirs.pop(key, [])
        records.sort(key=lambda p: (p["younger_junction_id"], p["older_junction_id"]))
        n = len(records)
        w = positive[key] / n if n else 0.0
        weight_sum = Sum()
        for p in records:
            identity = tuple(sorted((p["older_junction_id"], p["younger_junction_id"])))
            if identity in seen:
                raise ValueError(f"Duplicate unordered pair: {identity}")
            seen.add(identity)
            p.update(pair_id=f"X{len(pairs)+1:09d}", stratum_total_positive_pairs=positive[key], stratum_sampled_pairs=n, sampling_weight=w)
            weight_sum.add(w)
            pairs.append(p)
        if not count_only:
            require_close(weight_sum.value(), positive[key], "Cohort stratum weight reconstruction")
        strata.append(
            dict(
                rep=a.rep,
                younger_birth_cycle=cycle,
                distance_bin=DISTANCE_LABELS[di],
                birth_gap_bin=BIRTH_GAP_LABELS[gi],
                positive_initial_covariance_pairs=positive[key],
                zero_initial_covariance_pairs=zero[key],
                sampled_pairs=n,
                sampling_weight=w,
                sum_sampling_weights=weight_sum.value(),
            )
        )
    return (
        pairs,
        strata,
        dict(eligible_positive_pairs=total_positive, zero_initial_covariance_pairs=sum(zero.values()), out_of_bin_candidates=out_of_bins, pass1_seconds=time.monotonic() - start),
    )

def cycle_row(a, cycle, h, b):
    return dict(
        rep=a.rep,
        observation_cycle=cycle,
        cycle=cycle,
        generations_since_first_birth=cycle - a.first_birth_cycle,
        population_haplotypes=h,
        n_formed_sampled_pairs=b.n,
        estimated_pair_count=b.w.value(),
        sum_sampling_weights=b.w.value(),
        weighted_D=b.d.value(),
        twice_weighted_D=2 * b.d.value(),
    )

def focal_row(p, age, cycle, h, result):
    z1, z2, joint, d, wd = result
    row = {k: p[k] for k in FOCAL_FIELDS if k in p}
    row.update(
        follow_age=age,
        observation_cycle=cycle,
        population_haplotypes=h,
        Z_older=z1,
        Z_younger=z2,
        Z_joint=joint,
        D=d,
        weighted_D=wd,
        pair_relative_covariance=d / p["D_initial"],
        weighted_D_initial=p["sampling_weight"] * p["D_initial"],
    )
    return row


# COVARIANCE MEASUREMENT
# Follow sampled pairs through time and aggregate their weighted covariance by cycle and focal age.
def observe(a, populations, edges, positions, births, pairs, strata, writers):
    start = time.monotonic()
    n_needed = len({p[k] for p in pairs for k in ("older_junction_id", "younger_junction_id")})
    starts = defaultdict(list)
    true_starts = defaultdict(int)
    
    for p in pairs:
        starts[p["younger_birth_cycle"]].append(p)
    for r in strata:
        true_starts[r["younger_birth_cycle"]] += r["positive_initial_covariance_pairs"]
        
    ages = set(a.focal_ages)
    age_buckets = defaultdict(Bucket)
    active, previous = [], {}
    formed_true = focal_rows = focal_observations = age_zero_checked = pair_evaluations = 0
    propagation_seconds = evaluation_seconds = 0.0
    h_values = set()
    
    for cycle in range(a.first_birth_cycle, a.sampling_cycle + 1):
        tick = time.monotonic()
        current = propagate(cycle, a.first_birth_cycle, populations, edges, previous, positions)
        for jid, node in births.get(cycle, ()):
            current[node].add(jid)
        carriers = defaultdict(set)
        for node, ids in current.items():
            for jid in ids:
                carriers[jid].add(node)
        propagation_seconds += time.monotonic() - tick
        tick = time.monotonic()
        active.extend(starts.pop(cycle, ()))
        formed_true += true_starts[cycle]
        h = len(populations[cycle])
        h_values.add(h)
        total = Bucket()
        groups = {k: defaultdict(Bucket) for k in BREAKDOWNS if k != "total"}
        for p in active:
            # Exactly one D evaluation per formed sampled pair per generation.
            result = evaluate(p, carriers, h)
            pair_evaluations += 1
            wd, w = result[4], p["sampling_weight"]
            age = cycle - p["younger_birth_cycle"]
            if age == 0:
                if result[:3] != (p["older_Z_at_younger_birth"], 1, 1):
                    raise ValueError("Age-zero carrier counts disagree with birth eligibility")
                require_close(result[3], p["D_initial"], "Age-zero D")
                age_zero_checked += 1
            total.add(w, wd)
            for name, keys in BREAKDOWNS.items():
                if keys:
                    groups[name][tuple(p[k] for k in keys)].add(w, wd)
            if age in ages:
                focal_observations += 1
                age_buckets[(age, p["distance_bin"])].add(w, wd, w * p["D_initial"])
                if a.write_focal_pairs:
                    writers["focal"].writerow(focal_row(p, age, cycle, h, result))
                    focal_rows += 1
        require_close(total.w.value(), formed_true, f"Formed pair count at cycle {cycle}")
        writers["total"].writerow(cycle_row(a, cycle, h, total))
        
        for name, grouped in groups.items():
            # Every grouping partitions the same formed sample, including extinct pairs.
            if sum(b.n for b in grouped.values()) != total.n:
                raise ValueError("Grouped sample counts disagree")
            require_close(math.fsum(b.w.value() for b in grouped.values()), total.w.value(), "Grouped weights")
            require_close(math.fsum(b.d.value() for b in grouped.values()), total.d.value(), "Grouped D")
            for key, b in sorted(grouped.items()):
                row = cycle_row(a, cycle, h, b)
                row.update(zip(BREAKDOWNS[name], key))
                writers[name].writerow(row)
        evaluation_seconds += time.monotonic() - tick
        previous = current
        progress(
            a,
            "Pass 2",
            cycle,
            start,
            f"formed={len(active):,}; true eligible={formed_true:,}; focal rows={focal_rows:,}; "
            f"propagation={propagation_seconds:.1f}s; evaluation/output={evaluation_seconds:.1f}s",
        )
        
    if age_zero_checked != len(pairs):
        raise ValueError("Not all sampled births were checked at age zero")
    expected_focal = sum(p["younger_birth_cycle"] + age <= a.sampling_cycle for p in pairs for age in ages)
    if focal_observations != expected_focal or focal_rows != (expected_focal if a.write_focal_pairs else 0):
        raise ValueError("Focal observation count mismatch")
    # Only one temporary distance vector at a time. No pair-age records in RAM.
    by_distance = defaultdict(list)
    for p in pairs:
        by_distance[p["distance_bin"]].append(p)
    for (age, distance), b in sorted(age_buckets.items()):
        distances = [p["distance_mb"] for p in by_distance[distance] if p["younger_birth_cycle"] + age <= a.sampling_cycle]
        writers["age"].writerow(
            dict(
                rep=a.rep,
                follow_age=age,
                distance_bin=distance,
                n_sampled_pairs=b.n,
                median_distance_mb=statistics.median(distances),
                estimated_pair_count=b.w.value(),
                sum_sampling_weights=b.w.value(),
                weighted_D_initial=b.d0.value(),
                weighted_D=b.d.value(),
                relative_covariance_contribution=b.d.value() / b.d0.value(),
                N_e=(next(iter(h_values)) / 2 if len(h_values) == 1 else ""),
            )
        )
    return dict(
        pass2_seconds=time.monotonic() - start,
        propagation_seconds=propagation_seconds,
        evaluation_output_seconds=evaluation_seconds,
        focal_rows=focal_rows,
        focal_observations=focal_observations,
        age_zero_pairs_checked=age_zero_checked,
        pair_generation_evaluations=pair_evaluations,
        tracked_junction_identities=n_needed,
        population_haplotype_counts=sorted(h_values),
        formed_counts_and_group_totals_checked_each_cycle=True,
    )


# RUN EXTRACTION
# Run the cohort-aware extraction while reserving outputs and recording validation details in a manifest.
def run(a):
    import tskit

    start = time.monotonic()
    out = Path(a.outdir)
    if not out.is_dir():
        raise NotADirectoryError(f"Output directory must already exist: {out}")
    filenames = output_filenames(a)
    paths = {k: out / v for k, v in filenames.items()}
    existing = [str(p) for p in paths.values() if p.exists() or p.is_symlink()]
    if existing:
        raise FileExistsError("Refusing to overwrite target(s): " + ", ".join(existing))
    manifest = dict(
        status="running",
        arguments=vars(a),
        python=sys.version,
        tskit_version=tskit.__version__,
        outputs=filenames,
        mode="sampling_plan_only" if a.sampling_plan_only else "production",
        sample_per_stratum=a.sample_per_stratum,
        sampling_design="younger-birth-cycle x distance x birth-gap sampling",
        write_focal_pairs=bool(a.write_focal_pairs and not a.sampling_plan_only),
        sampling_strata=["younger_birth_cycle", "distance_bin", "birth_gap_bin"],
        sampling_method=("eligible-stratum counting only; no reservoirs" if a.sampling_plan_only else "uniform Algorithm R; deterministic sorted identity enumeration"),
        distance_edges_mb=DISTANCE_EDGES_MB,
        birth_gap_edges=BIRTH_GAP_EDGES,
        bins="right-closed, include lowest; out-of-bin candidates excluded and counted",
        includes_age_zero_in_cycle_summaries=True,
        retains_extinct_pairs=True,
        focal_summary="sum(w*D)/sum(w*D_initial) over follow-ups available at each age",
        scope="Positive-initial shared-history distinct-age pairs in original distance/gap bins",
        validation_scope="synthetic self-tests; no new real-data regression claimed",
        script_sha256=sha256(__file__),
    )
    # The manifest is the exclusive run reservation. No existing file is replaced.
    with paths["manifest"].open("x+", encoding="utf-8") as mf:

        def save_manifest():
            mf.seek(0)
            json.dump(manifest, mf, indent=2)
            mf.write("\n")
            mf.truncate()
            mf.flush()

        save_manifest()
        try:
            with ExitStack() as stack:
                fields = dict(
                    pairs=PAIR_FIELDS,
                    strata=STRATA_FIELDS,
                    focal=FOCAL_FIELDS,
                    age=AGE_FIELDS,
                    **{k: CYCLE_FIELDS + list(v) for k, v in BREAKDOWNS.items()},
                )
                writers = {}
                fields["plan"] = PLAN_FIELDS
                for name in filenames:
                    if name == "manifest":
                        continue
                    fieldnames = fields[name]
                    handle = stack.enter_context(paths[name].open("x", newline="", encoding="utf-8"))
                    writers[name] = csv.DictWriter(handle, fieldnames=fieldnames)
                    writers[name].writeheader()
                manifest["inputs"] = {}
                for name in ("trees", "births"):
                    p = Path(getattr(a, name))
                    st = p.stat()
                    manifest["inputs"][name] = dict(path=str(p.resolve()), bytes=st.st_size, mtime_ns=st.st_mtime_ns)
                    if a.hash_inputs:
                        manifest["inputs"][name]["sha256"] = sha256(p)
                print(f"Loading trees: {a.trees}", flush=True)
                ts = tskit.load(a.trees)
                populations, edges = build_inputs(ts, a)
                positions, birth_cycles, births = load_all_births(a.births, ts, a, populations)
                print(f"{ts.num_nodes:,} nodes; {ts.num_edges:,} edges; {len(positions):,} births", flush=True)
                # All required tree data have been materialized into independent structures.
                del ts
                pairs, strata, diagnostics = sample_pairs(a, populations, edges, positions, birth_cycles, births, count_only=a.sampling_plan_only)
                manifest.update(diagnostics, n_sampled_pairs=len(pairs), n_strata=len(strata), n_positive_strata=sum(r["positive_initial_covariance_pairs"] > 0 for r in strata))
                if a.sampling_plan_only:
                    plan = sampling_plan(strata, a.candidate_caps, a.rep)
                    writers["plan"].writerows(plan)
                    manifest["sampling_plan"] = plan
                    print(f"Eligible positive pairs: {diagnostics['eligible_positive_pairs']:,}; " f"cohort-aware strata: {len(strata):,}", flush=True)
                    for r in plan:
                        print(f"Cap {r['sample_per_cohort_stratum']}: " f"retain {r['retained_pairs']:,} pairs " f"({r['retained_fraction']:.2%})", flush=True)
                else:
                    writers["pairs"].writerows(pairs)
                    writers["strata"].writerows(strata)
                    save_manifest()
                    # Release metadata and restrict propagation to sampled identities.
                    del birth_cycles
                    needed = {p[k] for p in pairs for k in ("older_junction_id", "younger_junction_id")}
                    positions = {j: positions[j] for j in needed}
                    births = {c: [(j, n) for j, n in rows if j in needed] for c, rows in births.items()}
                    del needed
                    manifest.update(observe(a, populations, edges, positions, births, pairs, strata, writers))
                for name in ("trees", "births"):
                    st = Path(getattr(a, name)).stat()
                    before = manifest["inputs"][name]
                    if (st.st_size, st.st_mtime_ns) != (before["bytes"], before["mtime_ns"]):
                        raise ValueError(f"{name} input changed during extraction")
                manifest["n_counted_cycles"] = a.sampling_cycle - a.first_birth_cycle + 1
                manifest["n_observation_cycles"] = 0 if a.sampling_plan_only else manifest["n_counted_cycles"]
            manifest.update(status="complete", elapsed_seconds=time.monotonic() - start)
            save_manifest()
            print(f'Complete: {out}; runtime={manifest["elapsed_seconds"]:.1f}s', flush=True)
            return manifest
        except BaseException as exc:
            manifest.update(status="failed", error=f"{type(exc).__name__}: {exc}", elapsed_seconds=time.monotonic() - start)
            save_manifest()
            raise


# SELF TESTS
def self_test():
    import io
    import tskit
    import unittest
    from contextlib import redirect_stdout, redirect_stderr
    from unittest import mock
    from types import SimpleNamespace

    def write_csv(path, rows):
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)

    def rows(path):
        return list(read_csv(path, []))

    # Build two early and twenty late eligible pairs in the same distance and gap bins.
    def fixture(root):
        tables = tskit.TableCollection(100.0)
        for _ in range(3):
            tables.populations.add_row()
        nodes = {c: [tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=4 - c, population=2) for _ in range(4)] for c in range(1, 5)}
        parents = {2: [0, 1, 2, 3], 3: [1, 1, 2, 3], 4: [1, 1, 2, 3]}
        for c, mapping in parents.items():
            for i, parent in enumerate(mapping):
                # Same-parent edge boundary at an older junction position.
                for l, r in [(0, 5), (5, 100)]:
                    tables.edges.add_row(l, r, nodes[c - 1][parent], nodes[c][i])
        tables.sort()
        tables.tree_sequence().dump(root / "input.trees")
        records = [dict(junction_id=f"early{i}", cycle=1, birth_node=nodes[1][0], position=5 + i) for i in range(2)]
        records += [dict(junction_id=f"late{i}", cycle=1, birth_node=nodes[1][1], position=10 + i) for i in range(20)]
        records += [dict(junction_id="young2", cycle=2, birth_node=nodes[2][0], position=80), dict(junction_id="young3", cycle=3, birth_node=nodes[3][0], position=90)]
        write_csv(root / "births.csv", records)
        return tables, nodes

    def arguments(root, out="out", cap=1, ages="1,2", focal=True):
        (root / out).mkdir(exist_ok=True)
        return parse_args(
            [
                "--trees",
                str(root / "input.trees"),
                "--births",
                str(root / "births.csv"),
                "--outdir",
                str(root / out),
                "--first-birth-cycle",
                "1",
                "--sampling-cycle",
                "4",
                "--sample-per-cohort-stratum",
                str(cap),
                "--focal-ages",
                ages,
                "--seed",
                "17",
            ]
            + (["--write-focal-pairs"] if focal else [])
        )

    class Checks(unittest.TestCase):
        def test_final_cli_defaults_and_legacy_alias(self):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                fixture(root)
                base = ["--trees", str(root / "input.trees"), "--births", str(root / "births.csv"), "--outdir", str(root), "--first-birth-cycle", "1", "--sampling-cycle", "4"]
                a = parse_args(base)
                self.assertEqual(a.sample_per_stratum, 50)
                self.assertFalse(a.write_focal_pairs)
                self.assertFalse(a.sampling_plan_only)
                self.assertEqual(a.candidate_caps, [10, 20, 50, 100, 250])
                legacy = parse_args(base + ["--sample-per-stratum", "2"])
                modern = parse_args(base + ["--sample-per-cohort-stratum", "2"])
                self.assertEqual(vars(legacy), vars(modern))
                for cap_arg in ("0", "-1", "bad", ""):
                    with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                        parse_args(base + ["--candidate-caps", cap_arg])

        def test_optional_focal_output_identical_summaries(self):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                fixture(root)
                a = arguments(root, out="default", ages="0,1,2", focal=False)
                # Prove the default path never even constructs focal row dictionaries.
                with redirect_stdout(io.StringIO()), mock.patch.dict(globals(), focal_row=mock.Mock(side_effect=AssertionError("focal row constructed"))):
                    default_report = run(a)
                self.assertFalse((root / "default" / FILENAMES["focal"]).exists())
                with redirect_stdout(io.StringIO()):
                    focal_report = run(arguments(root, out="focal", ages="0,1,2"))
                self.assertEqual(default_report["focal_rows"], 0)
                self.assertEqual(default_report["focal_observations"], focal_report["focal_rows"])
                self.assertEqual(default_report["pair_generation_evaluations"], focal_report["pair_generation_evaluations"])
                for key, filename in FILENAMES.items():
                    if key not in ("manifest", "focal"):
                        self.assertEqual((root / "default" / filename).read_bytes(), (root / "focal" / filename).read_bytes())
                # An unrelated preexisting focal CSV is ignored and preserved in default mode.
                b = arguments(root, out="existing_focal", focal=False)
                old = root / "existing_focal" / FILENAMES["focal"]
                old.write_text("previous focal output\n")
                with redirect_stdout(io.StringIO()):
                    run(b)
                self.assertEqual(old.read_text(), "previous focal output\n")
                self.assertNotIn("focal", default_report["outputs"])

        def test_sampling_plan_counts_and_production_after_plan(self):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                fixture(root)
                a = arguments(root, focal=False)
                a.sampling_plan_only = True
                a.candidate_caps = [1, 2, 10]
                # Count-only must not offer reservoir candidates, evaluate pairs, or observe.
                with redirect_stdout(io.StringIO()), mock.patch.dict(
                    globals(), {name: mock.Mock(side_effect=AssertionError(name + " called in planning")) for name in ("reservoir_offer", "observe", "evaluate")}
                ):
                    report = run(a)
                self.assertEqual(report["status"], "complete")
                self.assertEqual(report["eligible_positive_pairs"], 22)
                self.assertEqual(report["n_strata"], 2)
                self.assertEqual(report["n_sampled_pairs"], 0)
                self.assertEqual({p.name for p in (root / "out").iterdir()}, set(PLAN_FILENAMES.values()))
                plan = rows(root / "out" / PLAN_FILENAMES["plan"])
                self.assertEqual([int(r["retained_pairs"]) for r in plan], [2, 4, 12])
                self.assertEqual({int(r["eligible_positive_pairs"]) for r in plan}, {22})
                for row in plan:
                    cap = int(row["sample_per_cohort_stratum"])
                    with redirect_stdout(io.StringIO()):
                        result = run(arguments(root, out="cap" + str(cap), cap=cap, focal=False))
                    self.assertEqual(result["n_sampled_pairs"], int(row["retained_pairs"]))
                # Separate reservations allow plan then production in the exact same directory.
                with redirect_stdout(io.StringIO()):
                    production = run(arguments(root, focal=False))
                self.assertEqual(production["status"], "complete")
                self.assertEqual(production["sample_per_stratum"], 1)
                before = {p.name: p.read_bytes() for p in (root / "out").iterdir()}
                with self.assertRaises(FileExistsError):
                    run(a)
                self.assertEqual(before, {p.name: p.read_bytes() for p in (root / "out").iterdir()})
                # Explicitly define the empty/zero-only stratum cases.
                zero = sampling_plan([dict(positive_initial_covariance_pairs=0)], [1], 1)[0]
                self.assertEqual((zero["cohort_aware_strata"], zero["positive_cohort_aware_strata"], zero["retained_pairs"], zero["retained_fraction"]), (1, 0, 0, 0.0))
                self.assertEqual(sampling_plan([], [10], 1)[0]["retained_pairs"], 0)

        def test_mode_specific_overwrite_protection(self):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                fixture(root)
                for mode in ("default", "focal", "plan"):
                    a = arguments(root, out=mode, focal=mode == "focal")
                    a.sampling_plan_only = mode == "plan"
                    for i, filename in enumerate(output_filenames(a).values()):
                        out = root / (mode + str(i))
                        out.mkdir()
                        a.outdir = str(out)
                        (out / filename).write_text("preserve target\n")
                        before = {p.name: p.read_bytes() for p in out.iterdir()}
                        with self.assertRaises(FileExistsError):
                            run(a)
                        self.assertEqual(before, {p.name: p.read_bytes() for p in out.iterdir()})
                # Planning also ignores preexisting production targets.
                a = arguments(root, out="production_exists", focal=False)
                for filename in FILENAMES.values():
                    (root / "production_exists" / filename).write_text("preserve production\n")
                a.sampling_plan_only = True
                with redirect_stdout(io.StringIO()):
                    run(a)
                for filename in FILENAMES.values():
                    self.assertEqual((root / "production_exists" / filename).read_text(), "preserve production\n")
                # Existing-directory contract is enforced without creating any directory.
                a.outdir = str(root / "missing")
                with self.assertRaises(NotADirectoryError):
                    run(a)
                self.assertFalse((root / "missing").exists())

        def test_prior_final_outputs_preserved_in_place(self):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                fixture(root)
                a = arguments(root, focal=False)
                out = root / "out"
                old_names = [filename.replace("_final.csv", ".csv") for key, filename in FILENAMES.items() if key != "manifest"]
                old_names += ["cross_generation_sampling_plan.csv", "cross_generation_sampling_plan_manifest.json"]
                before = {}
                for name in old_names:
                    before[name] = ("prior analysis: " + name + "\n").encode()
                    (out / name).write_bytes(before[name])
                self.assertTrue(set(old_names).isdisjoint(FILENAMES.values()))
                self.assertTrue(set(old_names).isdisjoint(PLAN_FILENAMES.values()))
                with redirect_stdout(io.StringIO()):
                    production = run(a)
                    a.sampling_plan_only = True
                    plan = run(a)
                self.assertEqual(production["status"], "complete")
                self.assertEqual(plan["status"], "complete")
                self.assertEqual(production["outputs"], output_filenames(arguments(root, focal=False)))
                for name, content in before.items():
                    self.assertEqual((out / name).read_bytes(), content)

        def test_boundary_rules(self):
            populations = {2: [10, 11, 12, 13, 14]}
            edges = {10: [(0, 5, 0), (5, 10, 0)], 11: [(0, 5, 0), (5, 10, 1)], 12: [(0, 10, 0)], 13: [(0, 4, 0), (5, 10, 0)], 14: [(5, 10, 0)]}
            positions = {"at": 5, "in": 2, "left": 0, "right": 10}
            current = propagate(2, 1, populations, edges, {0: set(positions)}, positions)
            self.assertEqual(current[10], {"at", "in"})
            self.assertEqual(current[11], {"in"})
            self.assertEqual(current[12], {"at", "in"})
            self.assertEqual(current[13], {"in"})
            self.assertFalse(current.get(14))
            self.assertFalse(propagate(1, 1, {}, {}, {}, {}))

        def test_tracking_subset_is_exact(self):
            rng = random.Random(20261112)
            positions = {str(i): float(i + 1) for i in range(9)}
            needed = {"1", "4", "7"}
            full = {i: {j for j in positions if rng.random() < 0.5} for i in range(6)}
            restricted = {i: ids & needed for i, ids in full.items()}
            for cycle in range(2, 32):
                children = list(range(cycle * 6, cycle * 6 + 6))
                parents = list(full)
                edges = {c: [(0, 5, rng.choice(parents)), (5, 10, rng.choice(parents))] for c in children}
                full = propagate(cycle, 1, {cycle: children}, edges, full, positions)
                restricted = propagate(cycle, 1, {cycle: children}, edges, restricted, positions)
                full[children[0]].add("4")
                restricted[children[0]].add("4")
                for child in children:
                    self.assertEqual(full.get(child, set()) & needed, restricted.get(child, set()))

        def test_negative_extinct_and_compensated_sum(self):
            p = dict(older_junction_id="o", younger_junction_id="y", sampling_weight=3.0)
            self.assertEqual(evaluate(p, {"o": {0}, "y": {1}}, 2), (1, 1, 0, -0.25, -0.75))
            self.assertEqual(evaluate(p, {"o": {0}}, 2), (1, 0, 0, 0.0, 0.0))
            self.assertEqual(evaluate(p, {}, 2), (0, 0, 0, 0.0, 0.0))
            s = Sum()
            for x in (1e16, 1.0, -1e16):
                s.add(x)
            self.assertEqual(s.value(), 1.0)

        def test_bin_boundaries(self):
            for edges in (DISTANCE_EDGES_MB, BIRTH_GAP_EDGES):
                self.assertEqual(numeric_bin(edges[0], edges), 0)
                for i in range(1, len(edges)):
                    self.assertEqual(numeric_bin(edges[i], edges), i - 1)
                self.assertIsNone(numeric_bin(edges[-1] + 1, edges))
                self.assertIsNone(numeric_bin(-1, edges))
                self.assertIsNone(numeric_bin(float("nan"), edges))

        def test_uniform_reservoir(self):
            # Each of five identities should have inclusion probability 2/5.
            inclusion = [0] * 5
            for seed in range(3000):
                rng, reservoir = random.Random(seed), []
                for i in range(5):
                    slot = reservoir_offer(reservoir, i + 1, 2, rng)
                    if slot is not None:
                        if slot == len(reservoir):
                            reservoir.append(i)
                        else:
                            reservoir[slot] = i
                self.assertEqual(len(set(reservoir)), 2)
                for i in reservoir:
                    inclusion[i] += 1
            self.assertTrue(all(abs(n - 1200) < 100 for n in inclusion), inclusion)

        def test_unequal_cohorts_end_to_end(self):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                fixture(root)
                out = root / "out"
                out.mkdir()
                (out / "existing_analysis.csv").write_text("preserve me\n")
                for name in BREAKDOWNS:
                    (out / f"cross_generation_{name}_by_cycle.csv").write_text("previous run\n")
                a = arguments(root)
                with redirect_stdout(io.StringIO()):
                    report = run(a)
                self.assertEqual(report["status"], "complete")
                self.assertEqual((out / "existing_analysis.csv").read_text(), "preserve me\n")
                for name in BREAKDOWNS:
                    self.assertEqual((out / f"cross_generation_{name}_by_cycle.csv").read_text(), "previous run\n")
                total = rows(out / FILENAMES["total"])
                self.assertEqual([int(r["n_formed_sampled_pairs"]) for r in total], [0, 1, 2, 2])
                self.assertEqual([float(r["estimated_pair_count"]) for r in total], [0, 2, 22, 22])
                self.assertEqual([float(r["weighted_D"]) for r in total], [0.0, 0.375, 2.5, 0.0])
                self.assertEqual([float(r["twice_weighted_D"]) for r in total], [0.0, 0.75, 5.0, 0.0])
                pairs = rows(out / FILENAMES["pairs"])
                self.assertEqual(len(pairs), 2)
                self.assertEqual(len({frozenset((p["older_junction_id"], p["younger_junction_id"])) for p in pairs}), 2)
                strata = rows(out / FILENAMES["strata"])
                self.assertEqual([int(r["positive_initial_covariance_pairs"]) for r in strata], [2, 20])
                for r in strata:
                    subset = [p for p in pairs if all(p[k] == r[k] for k in ("younger_birth_cycle", "distance_bin", "birth_gap_bin"))]
                    self.assertAlmostEqual(sum(float(p["sampling_weight"]) for p in subset), int(r["positive_initial_covariance_pairs"]))
                # Mutation guard: one global weight gives 11 early pairs instead of the true 2.
                incorrect_global_weight = 22 / 2
                early_sampled = sum(int(p["younger_birth_cycle"]) <= 2 for p in pairs)
                self.assertNotEqual(early_sampled * incorrect_global_weight, 2)
                self.assertEqual(float(total[1]["estimated_pair_count"]), 2)
                # A global reservoir has the same problem: its early estimate is either 0 or 22.
                old_reservoir, old_rng = [], random.Random(17)
                for i, cohort in enumerate([2] * 2 + [3] * 20, 1):
                    slot = reservoir_offer(old_reservoir, i, 1, old_rng)
                    if slot is not None:
                        if slot == len(old_reservoir):
                            old_reservoir.append(cohort)
                        else:
                            old_reservoir[slot] = cohort
                self.assertNotEqual(sum(c <= 2 for c in old_reservoir) * 22, 2)
                for name in BREAKDOWNS:
                    grouped = rows(out / FILENAMES[name])
                    for t in total:
                        subset = [r for r in grouped if r["cycle"] == t["cycle"]]
                        for key in ("n_formed_sampled_pairs", "estimated_pair_count", "sum_sampling_weights", "weighted_D", "twice_weighted_D"):
                            self.assertAlmostEqual(math.fsum(float(r[key]) for r in subset), float(t[key]))
                focal = rows(out / FILENAMES["focal"])
                self.assertEqual(len(focal), 3)
                self.assertEqual(set(int(r["follow_age"]) for r in focal), {1, 2})
                self.assertEqual([(int(r["Z_older"]), int(r["Z_younger"]), int(r["Z_joint"])) for r in focal], [(0, 0, 0), (0, 0, 0), (2, 0, 0)])
                for r in focal:
                    self.assertEqual(int(r["observation_cycle"]), int(r["younger_birth_cycle"]) + int(r["follow_age"]))
                summaries = rows(out / FILENAMES["age"])
                for s in summaries:
                    subset = [r for r in focal if r["follow_age"] == s["follow_age"] and r["distance_bin"] == s["distance_bin"]]
                    self.assertEqual(int(s["n_sampled_pairs"]), len(subset))
                    for key in ("weighted_D", "weighted_D_initial"):
                        self.assertAlmostEqual(float(s[key]), math.fsum(float(r[key]) for r in subset))
                    w = math.fsum(float(r["sampling_weight"]) for r in subset)
                    self.assertAlmostEqual(float(s["estimated_pair_count"]), w)
                    ratio = math.fsum(float(r["weighted_D"]) for r in subset) / math.fsum(float(r["weighted_D_initial"]) for r in subset)
                    self.assertAlmostEqual(float(s["relative_covariance_contribution"]), ratio)
                self.assertEqual(report["age_zero_pairs_checked"], 2)
                self.assertEqual(report["pair_generation_evaluations"], 5)
                before = {p.name: p.read_bytes() for p in out.iterdir()}
                with self.assertRaises(FileExistsError):
                    run(a)
                self.assertEqual(before, {p.name: p.read_bytes() for p in out.iterdir()})
                # Same seed and reordered birth rows produce identical result CSVs.
                write_csv(root / "births.csv", list(reversed(rows(root / "births.csv"))))
                with redirect_stdout(io.StringIO()):
                    run(arguments(root, out="again"))
                for name, filename in FILENAMES.items():
                    if name != "manifest":
                        self.assertEqual((out / filename).read_bytes(), (root / "again" / filename).read_bytes())
                # Exhaustive sample independently gives identical cycle totals.
                with redirect_stdout(io.StringIO()):
                    run(arguments(root, out="exhaustive", cap=100))
                exact = rows(root / "exhaustive" / FILENAMES["total"])
                self.assertEqual([r["weighted_D"] for r in exact], [r["weighted_D"] for r in total])

        def test_focal_pooling_ratio_of_weighted_sums(self):
            # Nonzero, unequal D0 and weights across cohorts/gaps; mean ratios
            # differs from the required ratio of sums.
            p1 = dict(older_junction_id="a", younger_junction_id="b", D_initial=0.2, sampling_weight=2.0, younger_birth_cycle=1, distance_mb=1.0)
            p2 = dict(p1, D_initial=0.1, sampling_weight=20.0, younger_birth_cycle=2)
            b = Bucket()
            for p, d in [(p1, 0.1), (p2, -0.05)]:
                b.add(p["sampling_weight"], p["sampling_weight"] * d, p["sampling_weight"] * p["D_initial"])
            self.assertAlmostEqual(b.d.value() / b.d0.value(), -0.8 / 2.4)
            self.assertNotAlmostEqual(b.d.value() / b.d0.value(), (0.5 - 0.5) / 2)

        def test_negative_focal_rows_and_aggregated_ratio_end_to_end(self):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                tables = tskit.TableCollection(10.0)
                for _ in range(3):
                    tables.populations.add_row()
                nodes = {c: [tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=4 - c, population=2) for _ in range(4)] for c in range(1, 5)}
                # Cycle 2: old=1, young=1, joint=1, D0=3/16.
                for i in range(4):
                    tables.edges.add_row(0, 10, nodes[1][i], nodes[2][i])
                # Cycle 3: young only on 0, old only on 1 and 2.
                for i, left_parent, right_parent in [(0, 1, 0), (1, 0, 1), (2, 0, 1), (3, 3, 3)]:
                    tables.edges.add_row(0, 5, nodes[2][left_parent], nodes[3][i])
                    tables.edges.add_row(5, 10, nodes[2][right_parent], nodes[3][i])
                # Cycle 4: young extinct; late young survives on haplotype 0.
                for i, par in enumerate([1, 2, 3, 3]):
                    tables.edges.add_row(0, 10, nodes[3][par], nodes[4][i])
                tables.sort()
                tables.tree_sequence().dump(root / "input.trees")
                write_csv(
                    root / "births.csv",
                    [
                        dict(junction_id="old", cycle=1, birth_node=nodes[1][0], position=2),
                        dict(junction_id="young", cycle=2, birth_node=nodes[2][0], position=8),
                        dict(junction_id="late", cycle=3, birth_node=nodes[3][1], position=7),
                    ],
                )
                with redirect_stdout(io.StringIO()):
                    run(arguments(root))
                focal = rows(root / "out" / FILENAMES["focal"])
                young1 = next(r for r in focal if r["younger_junction_id"] == "young" and r["follow_age"] == "1")
                late1 = next(r for r in focal if r["younger_junction_id"] == "late")
                self.assertEqual(float(young1["D"]), -0.125)
                self.assertEqual(float(late1["D"]), 0.125)
                self.assertEqual(float(young1["D_initial"]), 0.1875)
                self.assertEqual(float(late1["D_initial"]), 0.125)
                summary = next(r for r in rows(root / "out" / FILENAMES["age"]) if r["follow_age"] == "1")
                self.assertEqual(float(summary["relative_covariance_contribution"]), 0.0)
                mean_ratio = (float(young1["pair_relative_covariance"]) + float(late1["pair_relative_covariance"])) / 2
                self.assertNotAlmostEqual(mean_ratio, float(summary["relative_covariance_contribution"]))
                total = rows(root / "out" / FILENAMES["total"])
                self.assertEqual([float(r["weighted_D"]) for r in total], [0.0, 0.1875, 0.0, 0.125])
                with redirect_stdout(io.StringIO()):
                    run(arguments(root, out="no_focal", focal=False))
                self.assertFalse((root / "no_focal" / FILENAMES["focal"]).exists())
                self.assertEqual((root / "out" / FILENAMES["age"]).read_bytes(), (root / "no_focal" / FILENAMES["age"]).read_bytes())

        def test_multiple_group_partitions(self):
            # Direct observation fixture with two distances and two gap bins.
            # Both ages are zero here; subsequent extinction still retains counts.
            a = SimpleNamespace(first_birth_cycle=1, sampling_cycle=2, focal_ages=[0, 1], rep=1, progress_every=25, write_focal_pairs=True)
            populations = {1: [0, 1, 2, 3], 2: [4, 5, 6, 7]}
            edges = {4: [(0, 10, 0)], 5: [(0, 10, 1)], 6: [(0, 10, 2)], 7: [(0, 10, 3)]}
            positions = {"a": 2.0, "b": 3.0, "c": 7.0, "d": 8.0}
            births = {1: [("a", 0), ("b", 0), ("c", 1), ("d", 1)]}
            # Already-selected observation fixture checks partition accumulation,
            # independently of pass-1 biological eligibility tested elsewhere.
            pairs = []
            for old, young, distance, gap, w in [("a", "b", "0-5", "1-5", 2.0), ("c", "d", "5-10", "6-10", 3.0)]:
                p = dict.fromkeys(PAIR_FIELDS, 0)
                p.update(
                    rep=1,
                    pair_id=young,
                    older_junction_id=old,
                    younger_junction_id=young,
                    younger_birth_cycle=1,
                    older_Z_at_younger_birth=1,
                    D_initial=0.1875,
                    distance_bin=distance,
                    birth_gap_bin=gap,
                    sampling_weight=w,
                    distance_mb=w,
                )
                pairs.append(p)
            strata = [dict(younger_birth_cycle=1, positive_initial_covariance_pairs=5)]
            buffers, writers = {}, {}
            fields = dict(focal=FOCAL_FIELDS, age=AGE_FIELDS, **{k: CYCLE_FIELDS + list(v) for k, v in BREAKDOWNS.items()})
            for key, fieldnames in fields.items():
                buffers[key] = io.StringIO()
                writers[key] = csv.DictWriter(buffers[key], fieldnames=fieldnames)
                writers[key].writeheader()
            with redirect_stdout(io.StringIO()):
                observe(a, populations, edges, positions, births, pairs, strata, writers)
            totals = list(csv.DictReader(io.StringIO(buffers["total"].getvalue())))
            for name in ("distance", "birth_gap", "distance_birth_gap"):
                grouped = list(csv.DictReader(io.StringIO(buffers[name].getvalue())))
                self.assertEqual(len(grouped), 4)
                for total in totals:
                    group = [r for r in grouped if r["cycle"] == total["cycle"]]
                    for key in ("weighted_D", "estimated_pair_count", "n_formed_sampled_pairs"):
                        self.assertEqual(math.fsum(float(r[key]) for r in group), float(total[key]))

        def test_positive_eligibility_and_coborn_exclusion(self):
            a = SimpleNamespace(first_birth_cycle=1, sampling_cycle=2, seed=0, sample_per_stratum=50, rep=1, progress_every=25, write_focal_pairs=True)
            populations = {1: [0, 1], 2: [2, 3]}
            edges = {2: [(0, 10, 0)], 3: [(0, 10, 0)]}
            positions = {"old": 2.0, "new1": 4.0, "new2": 6.0}
            cycles = {"old": 1, "new1": 2, "new2": 2}
            births = {1: [("old", 0)], 2: [("new1", 2), ("new2", 2)]}
            with redirect_stdout(io.StringIO()):
                pairs, strata, diagnostic = sample_pairs(a, populations, edges, positions, cycles, births)
            self.assertEqual(pairs, [])
            self.assertEqual(diagnostic["zero_initial_covariance_pairs"], 2)
            self.assertEqual(len(strata), 1)
            # Old fixed in cycle 2 means D0=0; co-born new1/new2 are not counted.
            self.assertEqual(strata[0]["sampled_pairs"], 0)
            edges[3] = [(0, 10, 1)]
            with redirect_stdout(io.StringIO()):
                pairs, _, _ = sample_pairs(a, populations, edges, positions, cycles, births)
            self.assertEqual(len(pairs), 2)
            self.assertTrue(all(p["older_junction_id"] == "old" for p in pairs))

        def test_missing_generations_duplicate_births_and_safe_failure(self):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                tables, nodes = fixture(root)
                a = arguments(root)
                populations, _ = build_inputs(tables.tree_sequence(), a)
                a.first_birth_cycle = 0
                with self.assertRaisesRegex(ValueError, "Missing remembered"):
                    build_inputs(tables.tree_sequence(), a)
                a.first_birth_cycle = 1
                skipped = tables.copy()
                child = nodes[3][0]
                skipped.edges.clear()
                skipped.edges.add_row(0, 100, nodes[1][0], child)
                skipped.sort()
                with self.assertRaisesRegex(ValueError, "skips a cycle"):
                    build_inputs(skipped.tree_sequence(), a)
                records = rows(root / "births.csv")
                write_csv(root / "births.csv", records + [records[0]])
                with redirect_stdout(io.StringIO()), self.assertRaisesRegex(ValueError, "duplicate"):
                    run(a)
                manifest = json.loads((root / "out" / FILENAMES["manifest"]).read_text())
                self.assertEqual(manifest["status"], "failed")
                # An individual existing target also blocks without creating a manifest.
                other = root / "blocked"
                other.mkdir()
                (other / FILENAMES["age"]).write_text("untouched")
                a.outdir = str(other)
                with self.assertRaises(FileExistsError):
                    run(a)
                self.assertEqual(list(other.iterdir()), [other / FILENAMES["age"]])
                self.assertEqual((other / FILENAMES["age"]).read_text(), "untouched")

        def test_default_focal_ages_and_explicit_age_zero(self):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                fixture(root)
                a = arguments(root, ages="1,5,10,25,50,100")
                self.assertEqual(a.focal_ages, [1, 5, 10, 25, 50, 100])
                with redirect_stdout(io.StringIO()):
                    run(a)
                    run(arguments(root, out="age0", ages="0,1"))
                self.assertEqual({int(r["follow_age"]) for r in rows(root / "out" / FILENAMES["focal"])}, {1})
                explicit = rows(root / "age0" / FILENAMES["focal"])
                zero = [r for r in explicit if r["follow_age"] == "0"]
                self.assertEqual(len(zero), 2)
                self.assertTrue(all(float(r["D"]) == float(r["D_initial"]) for r in zero))

    result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Checks))
    if not result.wasSuccessful():
        raise SystemExit(1)


# COMMAND-LINE ENTRY POINT
if __name__ == "__main__":
    args = parse_args()
    if args.self_test:
        self_test()
    else:
        run(args)
