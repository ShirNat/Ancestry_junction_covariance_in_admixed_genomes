#!/usr/bin/env python3
import argparse
import csv
import json
import math
import random
import sqlite3
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path
from junction_utils import numeric_bin as shared_numeric_bin
from junction_utils import propagate_junctions


# OUTPUT FIELDS
EDGES = (0.0, 5.0, 10.0, 25.0, 50.0, 100.0, 150.0, 250.0)
LABELS = ("0-5", "5-10", "10-25", "25-50", "50-100", "100-150", "150-250")
PAIR_FIELDS = (
    "rep",
    "pair_id",
    "junction_1_id",
    "junction_2_id",
    "birth_cycle",
    "birth_node",
    "position_1",
    "position_2",
    "distance_bp",
    "distance_mb",
    "distance_bin",
    "population_haplotypes",
    "D_initial",
    "stratum_eligible_pairs",
    "stratum_sampled_pairs",
    "sampling_weight",
    "weighted_D_initial",
)
TRAJ_FIELDS = PAIR_FIELDS + (
    "birth_population_haplotypes",
    "follow_age",
    "observation_cycle",
    "is_focal_age",
    "Z_1",
    "Z_2",
    "Z_joint",
    "D",
    "pair_relative_covariance",
    "weighted_D",
)
STRATA_FIELDS = (
    "rep",
    "birth_cycle",
    "distance_bin",
    "eligible_pairs",
    "sampled_pairs",
    "sampling_weight",
    "population_haplotypes",
    "max_available_age",
    "available_focal_ages",
    "unavailable_focal_ages",
)
SUMMARY_FIELDS = (
    "rep",
    "scope",
    "birth_cycle",
    "observation_cycle",
    "follow_age",
    "distance_bin",
    "coverage",
    "population_haplotypes",
    "n_sampled_pairs",
    "estimated_pair_count",
    "weighted_D_initial",
    "weighted_D",
    "relative_covariance_contribution",
    "twice_weighted_D",
)
OUTPUTS = ("sampled_coborn_junction_pairs.csv", "coborn_pair_strata.csv", "coborn_pair_covariance.csv", "coborn_covariance_summary.csv", "coborn_extraction_manifest.json")

def numeric_bin(value, edges=EDGES):
    return shared_numeric_bin(value, edges)


# ARGUMENTS
def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    
    for flag in ("trees", "births", "outdir"):
        p.add_argument("--" + flag)
    for flag in ("sampling-cycle", "first-birth-cycle"):
        p.add_argument("--" + flag, type=int)
    p.add_argument("--admixed-pop", type=int, default=2)
    p.add_argument("--rep", type=int, default=1)
    p.add_argument("--sample-per-stratum", type=int, default=2000)
    p.add_argument("--seed", type=int, default=20261112)
    p.add_argument("--focal-ages", default="1,5,10,25,50,100")
    p.add_argument("--observation-mode", choices=("all", "focal"), default="all")
    p.add_argument("--all-trajectories", action="store_true")
    p.add_argument("--self-test", action="store_true")
    
    a = p.parse_args(argv)
    
    if a.self_test:
        return a
    for name in ("trees", "births", "outdir", "sampling_cycle", "first_birth_cycle"):
        if getattr(a, name) is None:
            p.error("--" + name.replace("_", "-") + " is required")
    if a.first_birth_cycle > a.sampling_cycle:
        p.error("--first-birth-cycle must be <= --sampling-cycle")
    if a.sample_per_stratum <= 0 or a.admixed_pop < 0:
        p.error("sample size must be positive and population ID nonnegative")
    try:
        tokens = a.focal_ages.split(",")
        ages = sorted(set(int(x.strip()) for x in tokens))
        if not ages or ages[0] <= 0:
            raise ValueError
    except ValueError:
        p.error("--focal-ages must be comma-separated positive integers")
    a.focal_ages = ages
    if a.all_trajectories and a.observation_mode != "all":
        p.error("--all-trajectories requires --observation-mode all")
    for name in ("trees", "births"):
        if not Path(getattr(a, name)).is_file():
            p.error(f"--{name} file does not exist")
    return a


# INPUT PREPARATION
# Convert identifiers and cycles without passing through floating point.
def exact_int(text, label):
    try:
        return int(text)
    except (ValueError, TypeError):
        raise ValueError(f"{label} must be an integer: {text!r}") from None

# Load, validate, and index each unique junction birth.
def load_births(path, ts, a, populations):
    births = defaultdict(list)
    positions = {}
    with Path(path).open(newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        required = {"junction_id", "cycle", "birth_node", "position"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"Birth CSV requires columns {sorted(required)}")
        for line, r in enumerate(reader, 2):
            jid = r["junction_id"]
            if not jid or not jid.strip() or jid in positions:
                raise ValueError(f"Empty or duplicate junction_id at CSV line {line}")
            cycle = exact_int(r["cycle"], "cycle")
            node = exact_int(r["birth_node"], "birth_node")
            pos = float(r["position"])
            if not a.first_birth_cycle <= cycle <= a.sampling_cycle:
                raise ValueError(f"Birth cycle {cycle} outside analysis interval; " "use the earliest birth cycle to include all cohorts")
            if not math.isfinite(pos) or not 0 < pos < ts.sequence_length:
                raise ValueError(f"Invalid internal junction position at line {line}")
            if node not in populations.get(cycle, set()):
                raise ValueError(f"Birth node {node} is not a remembered admixed " f"haplotype in cycle {cycle}")
            positions[jid] = pos
            births[cycle].append((jid, node, pos))
    for rows in births.values():
        rows.sort(key=lambda r: (r[1], r[2], r[0]))
        seen = set()
        for _, node, pos in rows:
            if (node, pos) in seen:
                raise ValueError("Duplicate junction position on a birth haplotype")
            seen.add((node, pos))
    return births, positions

# Index remembered admixed haplotypes and their inheritance edges by cycle.
def build_inputs(ts, a):
    populations = defaultdict(set)
    for nid in ts.samples():
        node = ts.node(nid)
        if node.population != a.admixed_pop:
            continue
        cycle = a.sampling_cycle - node.time
        if a.first_birth_cycle <= cycle <= a.sampling_cycle:
            if not math.isfinite(cycle) or cycle != int(cycle):
                raise ValueError("Remembered admixed sample has noninteger cycle")
            populations[int(cycle)].add(int(nid))
    missing = [c for c in range(a.first_birth_cycle, a.sampling_cycle + 1) if not populations.get(c)]
    if missing:
        raise ValueError(f"Missing remembered admixed haplotypes at cycles: {missing[:20]}")
    edges = defaultdict(list)
    for e in ts.edges():
        child = ts.node(e.child)
        cycle = a.sampling_cycle - child.time
        if cycle <= a.first_birth_cycle or e.child not in populations.get(cycle, ()):
            continue
        parent = ts.node(e.parent)
        if a.sampling_cycle - parent.time != cycle - 1:
            raise ValueError(f"Edge to node {e.child} skips a cycle; reference " "inheritance requires consecutive generations")
        if parent.population == a.admixed_pop and e.parent not in populations[cycle - 1]:
            raise ValueError(f"Admixed parent {e.parent} was not remembered")
        edges[int(e.child)].append((float(e.left), float(e.right), int(e.parent)))
    for child in edges:
        edges[child].sort()
    return populations, edges

# Propagate junction identities in deterministic child order.
def propagate(cycle, first, populations, edges, previous, positions):
    return propagate_junctions(cycle, first, populations, edges, previous, positions, sort_children=True)

# Yield each unordered pair once using a sorted window capped at 250 Mb.
def eligible_pairs(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row[1]].append(row)
    for node in sorted(groups):
        group = sorted(groups[node], key=lambda r: (r[2], r[0]))
        for i, left in enumerate(group):
            for j in range(i + 1, len(group)):
                right = group[j]
                distance = right[2] - left[2]
                if distance > EDGES[-1] * 1e6:
                    break
                yield left, right, numeric_bin(distance / 1e6), distance

# Maintain a uniform sample of eligible pairs without storing the full stratum.
def reservoir_add(reservoir, item, seen, cap, rng):
    if len(reservoir) < cap:
        reservoir.append(item)
    else:
        slot = rng.randrange(seen)
        if slot < cap:
            reservoir[slot] = item

# Calculate D from marginal and joint carrier counts among H haplotypes.
def covariance(z1, z2, joint, h):
    if h <= 0 or not (0 <= joint <= min(z1, z2) <= max(z1, z2) <= h):
        raise ValueError("Invalid carrier counts")
    return joint / h - (z1 / h) * (z2 / h)

# Select either every available follow-up age or only the requested focal ages.
def is_requested(birth, observation, ages, mode):
    age = observation - birth
    return age >= 0 and (mode == "all" or age in ages)

def csv_writer(path, fields, stack):
    f = stack.enter_context(path.open("w", newline="", encoding="utf-8"))
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    return w


# PAIR SAMPLING
# Sample independently within each birth-cycle and distance stratum and record inverse-probability weights.
def sample_pairs(a, births, populations, db, pair_writer, strata_writer):
    rng = random.Random(a.seed)
    serial = 0
    selected = set()
    totals = 0
    for cycle in range(a.first_birth_cycle, a.sampling_cycle + 1):
        reservoirs = [[] for _ in LABELS]
        counts = [0] * len(LABELS)
        for left, right, index, distance in eligible_pairs(births.get(cycle, ())):
            counts[index] += 1
            reservoir_add(reservoirs[index], (left, right, distance), counts[index], a.sample_per_stratum, rng)
        h = len(populations[cycle])
        d0 = covariance(1, 1, 1, h)
        for index, label in enumerate(LABELS):
            retained = sorted(reservoirs[index], key=lambda x: (x[0][1], x[0][0], x[1][0]))
            n = len(retained)
            weight = counts[index] / n if n else None
            max_age = a.sampling_cycle - cycle
            strata_writer.writerow(
                dict(
                    zip(
                        STRATA_FIELDS,
                        (
                            a.rep,
                            cycle,
                            label,
                            counts[index],
                            n,
                            weight,
                            h,
                            max_age,
                            ";".join(str(x) for x in a.focal_ages if x <= max_age),
                            ";".join(str(x) for x in a.focal_ages if x > max_age),
                        ),
                    )
                )
            )
            for left, right, distance in retained:
                serial += 1
                row = dict(
                    zip(
                        PAIR_FIELDS,
                        (
                            a.rep,
                            f"C{serial:09d}",
                            left[0],
                            right[0],
                            cycle,
                            left[1],
                            left[2],
                            right[2],
                            distance,
                            distance / 1e6,
                            label,
                            h,
                            d0,
                            counts[index],
                            n,
                            weight,
                            weight * d0,
                        ),
                    )
                )
                pair_writer.writerow(row)
                db.execute("INSERT INTO pairs VALUES (?, ?)", (cycle, json.dumps(row)))
                selected.update((left[0], right[0]))
        totals += sum(counts)
        if (cycle - a.first_birth_cycle) % 100 == 0 or cycle == a.sampling_cycle:
            print(f"Sampling cycle {cycle}: {totals:,} eligible, {serial:,} retained", flush=True)
    db.commit()
    return selected, totals, serial

# Accumulate sampling-weighted initial and observed covariance.
def add_sum(acc, row, d, h):
    # [n, sum weights, sum weighted D0, sum weighted D, H or None]
    acc[0] += 1
    acc[1] += row["sampling_weight"]
    acc[2] += row["weighted_D_initial"]
    acc[3] += row["sampling_weight"] * d
    if acc[4] != h:
        acc[4] = None

def new_sum(h):
    return [0, 0.0, 0.0, 0.0, h]

# Write one weighted covariance contribution for a cohort, observation cycle, or age.
def write_summary(writer, a, scope, birth, obs, age, label, acc):
    n, weight, d0, d, h = acc
    writer.writerow(dict(zip(SUMMARY_FIELDS, (a.rep, scope, birth, obs, age, label, a.observation_mode, h, n, weight, d0, d, d / d0 if d0 else None, 2 * d))))


# COVARIANCE MEASUREMENT
# Propagate only sampled junction identities, then measure their marginal and joint frequencies through time.
def measure(a, births, positions, populations, edges, db, selected, traj, summary):
    previous = {}
    pooled = {}
    nrows = nmeasure = 0
    empty = frozenset()
    focal = set(a.focal_ages)
    for cycle in range(a.first_birth_cycle, a.sampling_cycle + 1):
        current = propagate(cycle, a.first_birth_cycle, populations, edges, previous, positions)
        for jid, node, _ in births.get(cycle, ()):
            if jid in selected:
                current[node].add(jid)
        carriers = defaultdict(set)
        for node, ids in current.items():
            for jid in ids:
                carriers[jid].add(node)
        h = len(populations[cycle])
        if a.observation_mode == "all":
            query = db.execute("SELECT payload FROM pairs WHERE birth <= ? ORDER BY birth", (cycle,))
        else:
            cohorts = [cycle - age for age in a.focal_ages if cycle - age >= a.first_birth_cycle]
            placeholders = ",".join("?" for _ in cohorts)
            query = db.execute(f"SELECT payload FROM pairs WHERE birth IN ({placeholders}) " "ORDER BY birth", cohorts) if cohorts else ()
        cohort_sums = {}
        observation_sums = {}
        for (payload,) in query:
            row = json.loads(payload)
            birth = row["birth_cycle"]
            age = cycle - birth
            one = carriers.get(row["junction_1_id"], empty)
            two = carriers.get(row["junction_2_id"], empty)
            z1, z2 = len(one), len(two)
            # Avoid allocating the intersection for each pair.
            small, large = (one, two) if z1 <= z2 else (two, one)
            joint = sum(n in large for n in small)
            d = covariance(z1, z2, joint, h)
            nmeasure += 1
            if age in focal or a.all_trajectories:
                result = dict(row)
                result.update(
                    birth_population_haplotypes=row["population_haplotypes"],
                    population_haplotypes=h,
                    follow_age=age,
                    observation_cycle=cycle,
                    is_focal_age=int(age in focal),
                    Z_1=z1,
                    Z_2=z2,
                    Z_joint=joint,
                    D=d,
                    pair_relative_covariance=d / row["D_initial"] if row["D_initial"] else None,
                    weighted_D=row["sampling_weight"] * d,
                )
                traj.writerow(result)
                nrows += 1
            label = row["distance_bin"]
            for mapping, key in ((cohort_sums, (birth, label)), (observation_sums, label), (pooled, (age, label))):
                if key not in mapping:
                    mapping[key] = new_sum(h)
                add_sum(mapping[key], row, d, h)
        for (birth, label), acc in sorted(cohort_sums.items()):
            write_summary(summary, a, "cohort", birth, cycle, cycle - birth, label, acc)
        # Include empty distance bins as explicit zero contributions.
        for label in LABELS:
            write_summary(summary, a, "observation", None, cycle, None, label, observation_sums.get(label, new_sum(h)))
        previous = current
        if (cycle - a.first_birth_cycle) % 100 == 0 or cycle == a.sampling_cycle:
            print(f"Observation cycle {cycle}: {nmeasure:,} pair measurements; " f"{nrows:,} trajectory rows", flush=True)
    for (age, label), acc in sorted(pooled.items()):
        write_summary(summary, a, "age", None, None, age, label, acc)
    return nrows, nmeasure


# RUN EXTRACTION
def run(a):
    import contextlib
    import tskit

    start = time.monotonic()
    outdir = Path(a.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    if any((outdir / name).exists() for name in OUTPUTS):
        raise ValueError("Output files already exist; choose a fresh --outdir")
    ts = tskit.load(a.trees)
    populations, edges = build_inputs(ts, a)
    births, positions = load_births(a.births, ts, a, populations)
    if not positions:
        raise ValueError("Birth CSV contains no births")
    with tempfile.TemporaryDirectory(prefix=".coborn-", dir=outdir) as work:
        stage = Path(work)
        with contextlib.ExitStack() as stack:
            db = sqlite3.connect(stage / "pairs.sqlite")
            stack.callback(db.close)
            db.execute("PRAGMA temp_store=FILE")
            db.execute("CREATE TABLE pairs (birth INTEGER, payload TEXT)")
            db.execute("CREATE INDEX birth_idx ON pairs(birth)")
            pw = csv_writer(stage / OUTPUTS[0], PAIR_FIELDS, stack)
            sw = csv_writer(stage / OUTPUTS[1], STRATA_FIELDS, stack)
            tw = csv_writer(stage / OUTPUTS[2], TRAJ_FIELDS, stack)
            summary = csv_writer(stage / OUTPUTS[3], SUMMARY_FIELDS, stack)
            selected, eligible, sampled = sample_pairs(a, births, populations, db, pw, sw)
            rows, measurements = measure(a, births, positions, populations, edges, db, selected, tw, summary)
        manifest = dict(
            arguments=vars(a),
            tskit_version=tskit.__version__,
            eligible_pairs=eligible,
            sampled_pairs=sampled,
            trajectory_rows=rows,
            pair_measurements=measurements,
            birth_records=len(positions),
            elapsed_seconds=time.monotonic() - start,
            summary_coverage=a.observation_mode,
            absolute_cycle_complete_for_eligible_pair_class=a.observation_mode == "all",
            population_haplotypes_by_cycle={c: len(p) for c, p in populations.items()},
            reference="Local extract_different_age_junction_covariance_sampled.py",
            excluded="Different birth nodes, different birth cycles, distance >250 Mb",
            formula="D=Z_joint/H-(Z_1/H)*(Z_2/H); weight=eligible/sample",
            caveat="Remembered haplotypes must be complete populations, not subsamples",
        )
        (stage / OUTPUTS[4]).write_text(json.dumps(manifest, indent=2) + "\n")
        for name in OUTPUTS:
            (stage / name).replace(outdir / name)
    print(f"Complete: {sampled:,} sampled pairs, {rows:,} trajectory rows. Outputs: {outdir}", flush=True)
    return manifest


# SELF TESTS
def self_test():
    import unittest
    import tskit

    class Checks(unittest.TestCase):
        def test_argument_validation(self):
            import contextlib
            import io

            with tempfile.TemporaryDirectory() as temp:
                file = Path(temp) / "input"
                file.touch()
                base = ["--trees", str(file), "--births", str(file), "--outdir", temp, "--sampling-cycle", "3", "--first-birth-cycle", "1"]
                for extra in (
                    ["--sample-per-stratum", "0"],
                    ["--focal-ages", "0,1"],
                    ["--focal-ages", "1,,5"],
                    ["--first-birth-cycle", "4"],
                    ["--observation-mode", "focal", "--all-trajectories"],
                    ["--admixed-pop", "-1"],
                ):
                    with contextlib.redirect_stderr(io.StringIO()):
                        with self.assertRaises(SystemExit) as caught:
                            parse_args(base + extra)
                    self.assertEqual(caught.exception.code, 2)
                defaults = parse_args(base)
                self.assertEqual(defaults.sample_per_stratum, 2000)
                self.assertEqual(defaults.focal_ages, [1, 5, 10, 25, 50, 100])

        def test_bins(self):
            for i, edge in enumerate(EDGES):
                self.assertEqual(numeric_bin(edge), max(0, i - 1))
            for i in range(1, len(EDGES) - 1):
                self.assertEqual(numeric_bin(EDGES[i] + 1e-8), i)
            for x in (-1, 251, float("nan"), float("inf")):
                self.assertIsNone(numeric_bin(x))

        def test_pairs_and_weights(self):
            rows = [("a", 1, 1.0), ("b", 1, 2e6), ("c", 1, 6e6), ("d", 2, 1.0), ("e", 2, 2e6), ("f", 1, 300e6)]
            pairs = list(eligible_pairs(rows))
            self.assertEqual(len(pairs), 4)
            self.assertEqual(len({(x[0][0], x[1][0]) for x in pairs}), 4)
            self.assertEqual([sum(x[2] == i for x in pairs) for i in (0, 1)], [3, 1])
            r = []
            rng = random.Random(8)
            for seen in range(1, 101):
                reservoir_add(r, seen, seen, 7, rng)
            self.assertEqual(len(set(r)), 7)
            self.assertAlmostEqual(sum(100 / len(r) for _ in r), 100)
            # Across fixed deterministic seeds, every stream item has ~k/N inclusion.
            counts = [0] * 10
            for seed in range(3000):
                r = []
                rng = random.Random(seed)
                for seen in range(1, 11):
                    reservoir_add(r, seen - 1, seen, 2, rng)
                for item in r:
                    counts[item] += 1
            self.assertTrue(all(500 < n < 700 for n in counts), counts)

        def test_actual_stratum_sampling(self):
            import io
            from types import SimpleNamespace

            a = SimpleNamespace(seed=7, first_birth_cycle=1, sampling_cycle=2, sample_per_stratum=2, focal_ages=[1, 5], rep=1)
            births = {1: [(str(i), 0, float(i + 1)) for i in range(5)], 2: [("x", 2, 1.0), ("y", 2, 2.0)]}
            with sqlite3.connect(":memory:") as db:
                db.execute("CREATE TABLE pairs (birth INTEGER, payload TEXT)")
                pair_file, strata_file = io.StringIO(), io.StringIO()
                pw = csv.DictWriter(pair_file, fieldnames=PAIR_FIELDS)
                sw = csv.DictWriter(strata_file, fieldnames=STRATA_FIELDS)
                pw.writeheader()
                sw.writeheader()
                _, total, retained = sample_pairs(a, births, {1: {0, 1}, 2: {2, 3}}, db, pw, sw)
                self.assertEqual((total, retained), (11, 3))
                pair_file.seek(0)
                rows = list(csv.DictReader(pair_file))
                self.assertEqual([float(r["sampling_weight"]) for r in rows], [5.0, 5.0, 1.0])
                self.assertEqual(sum(float(r["sampling_weight"]) for r in rows), 11)
                self.assertEqual(sum(float(r["weighted_D_initial"]) for r in rows), 11 / 4)

        def test_covariance_and_timing(self):
            self.assertEqual(covariance(1, 1, 1, 4), 3 / 16)
            self.assertEqual(covariance(1, 1, 1, 1), 0)
            self.assertEqual(covariance(2, 2, 1, 4), 0)
            self.assertEqual(covariance(2, 2, 0, 4), -0.25)
            for birth in (1, 9):
                self.assertTrue(is_requested(birth, birth + 5, [1, 5], "focal"))
                self.assertFalse(is_requested(birth, birth + 4, [1, 5], "focal"))
                self.assertTrue(is_requested(birth, birth, [1, 5], "all"))
                self.assertFalse(is_requested(birth, birth - 1, [1, 5], "all"))

        def test_boundary_inheritance(self):
            pops = {1: {0, 1}, 2: {2, 3}}
            edges = {2: [(0, 5, 0), (5, 10, 0)], 3: [(0, 5, 0), (5, 10, 1)]}
            got = propagate(2, 1, pops, edges, {0: {"a", "b", "c"}}, {"a": 2, "b": 5, "c": 8})
            self.assertEqual(got[2], {"a", "b", "c"})
            self.assertEqual(got[3], {"a"})

        def test_end_to_end(self):
            with tempfile.TemporaryDirectory() as temp:
                root = Path(temp)
                tables = tskit.TableCollection(300e6)
                for _ in range(3):
                    tables.populations.add_row()
                # Three cycles, four complete haplotypes each. Cycle 2 splits
                # the birth pair across two children and copies it into a third.
                nodes = {}
                for cycle in (1, 2, 3):
                    nodes[cycle] = [tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=3 - cycle, population=2) for _ in range(4)]
                for c in (2, 3):
                    for i, child in enumerate(nodes[c]):
                        if c == 2 and i in (0, 1):
                            parents = [nodes[1][i], nodes[1][1 - i]]
                            tables.edges.add_row(0, 5e6, parents[0], child)
                            tables.edges.add_row(5e6, 300e6, parents[1], child)
                        else:
                            parent = nodes[c - 1][0 if c == 2 and i == 2 else i]
                            tables.edges.add_row(0, 300e6, parent, child)
                tables.sort()
                trees = root / "input.trees"
                tables.tree_sequence().dump(trees)
                births = root / "births.csv"
                births.write_text(
                    "junction_id,cycle,birth_node,position\n"
                    f"a,1,{nodes[1][0]},2000000\n"
                    f"b,1,{nodes[1][0]},8000000\n"
                    f"c,2,{nodes[2][3]},1000000\n"
                    f"d,2,{nodes[2][3]},3000000\n"
                )

                def execute(name, extra=()):
                    a = parse_args(
                        [
                            "--trees",
                            str(trees),
                            "--births",
                            str(births),
                            "--outdir",
                            str(root / name),
                            "--sampling-cycle",
                            "3",
                            "--first-birth-cycle",
                            "1",
                            "--focal-ages",
                            "1,2,5",
                            "--sample-per-stratum",
                            "1",
                            *extra,
                        ]
                    )
                    return run(a), a

                manifest, a = execute("one")
                _, _ = execute("two")

                def read(name):
                    with (Path(a.outdir) / name).open() as f:
                        return list(csv.DictReader(f))

                traj = read(OUTPUTS[2])
                self.assertEqual(len(traj), 3)
                first = next(r for r in traj if r["birth_cycle"] == "1" and r["follow_age"] == "1")
                self.assertEqual(tuple(int(first[x]) for x in ("Z_1", "Z_2", "Z_joint")), (2, 2, 1))
                self.assertEqual(float(first["D"]), 0)
                self.assertEqual(float(first["D_initial"]), 3 / 16)
                self.assertEqual(first["observation_cycle"], "2")
                self.assertEqual(manifest["pair_measurements"], 5)
                strata = read(OUTPUTS[1])
                self.assertEqual(len(strata), 21)
                self.assertEqual(sum(int(r["eligible_pairs"]) for r in strata), 2)
                summaries = read(OUTPUTS[3])
                at_birth = next(r for r in summaries if r["scope"] == "cohort" and r["birth_cycle"] == r["observation_cycle"] == "1")
                self.assertEqual(float(at_birth["weighted_D"]), 3 / 16)
                for name in OUTPUTS[:4]:
                    self.assertEqual((root / "one" / name).read_bytes(), (root / "two" / name).read_bytes())
                focal, _ = execute("focal", ["--observation-mode", "focal"])
                self.assertEqual(focal["pair_measurements"], 3)
                allrows, _ = execute("allrows", ["--all-trajectories"])
                self.assertEqual(allrows["trajectory_rows"], 5)
                with self.assertRaises(ValueError):
                    run(a)  # Existing output protection.
                a.sampling_cycle = 4
                with self.assertRaisesRegex(ValueError, "Missing remembered"):
                    build_inputs(tables.tree_sequence(), a)

    result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Checks))
    if not result.wasSuccessful():
        raise SystemExit(1)


# COMMAND-LINE ENTRY POINT
def main():
    a = parse_args()
    if a.self_test:
        self_test()
    else:
        run(a)

if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, sqlite3.Error) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
