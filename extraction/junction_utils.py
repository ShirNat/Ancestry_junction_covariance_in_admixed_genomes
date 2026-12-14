# Shared numerical helpers for the junction extraction scripts.
from __future__ import annotations
import bisect
import math
from collections import defaultdict


# Return the right-closed bin index used by the original extractors.
def numeric_bin(value, edges):
    if not math.isfinite(value) or not edges[0] <= value <= edges[-1]:
        return None
    return max(0, bisect.bisect_left(edges, value) - 1)


# Return the population mean, second moment, and variance.
def population_moments(count, total, total_squares):
    if count <= 0:
        return 0.0, 0.0, 0.0
    mean = total / count
    mean_square = total_squares / count
    variance_numerator = count * total_squares - total * total
    if variance_numerator < 0:
        raise RuntimeError("Population variance numerator is negative.")
    return mean, mean_square, variance_numerator / (count * count)


# Propagate junction identities with the original boundary conventions.
def propagate_junctions(cycle, first_birth_cycle, populations, edges_by_child, previous_carriers, positions, *, sort_children=False):
    current = defaultdict(set)
    if cycle <= first_birth_cycle:
        return current
    children = populations[cycle]
    if sort_children:
        children = sorted(children)
    for child in children:
        segments = edges_by_child.get(child, ())
        inherited = set()
        for left, right, parent in segments:
            for junction_id in previous_carriers.get(parent, ()):
                if left < positions[junction_id] < right:
                    inherited.add(junction_id)
        for index in range(1, len(segments)):
            _, left_end, left_parent = segments[index - 1]
            right_start, _, right_parent = segments[index]
            if left_end != right_start or left_parent != right_parent:
                continue
            for junction_id in previous_carriers.get(left_parent, ()):
                if positions[junction_id] == right_start:
                    inherited.add(junction_id)
        if inherited:
            current[child] = inherited
    return current
