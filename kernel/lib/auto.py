"""Shared Auto decision for the native sketch and frozen model."""

import json
import math
import sys

TIERS = ("Lite", "Medium", "High", "Max")


def total(xs):
    # Fixed summation order on every supported Python version.
    value = 0.0
    for x in xs:
        value += x
    return value


def distant_score(row, values, params):
    size = max(total(row["spectrum"]), 1)
    spectrum = [math.sqrt(x / size) for x in row["spectrum"]]
    distances = [
        min(
            (
                total((x - y) ** 2 for x, y in zip(spectrum, p["composition"]))
                for p in params["prototypes"]
                if p["tier"] == tier
            ),
            default=1,
        )
        for tier in TIERS[2:]
    ]
    high, maximum = row["exemplars"][2:]
    vector = values + [math.log((x + 1e-5) / (y + 1e-5)) for x, y in zip(high, maximum)]
    vector += [math.log((distances[1] + 1e-8) / (distances[0] + 1e-8)), row["query_gc"]]
    return params["bias"] + total(
        c * (x - m) / s
        for x, c, m, s in zip(vector, params["coef"], params["mean"], params["scale"])
    )


def decide(row, model):
    last = row["k"][-1]
    smaller = min(last["query"], last["reference"])
    if smaller < 32:
        return dict(tier="Max", reason="insufficient_distinct_kmers")
    if last["shared"] >= 32 and last["shared"] / smaller >= 0.85:
        return dict(tier="Lite", reason="near_identical_sketch")
    values = [
        math.log((k["shared"] + 0.5) / (min(k["query"], k["reference"]) + 1)) for k in row["k"]
    ]
    values += [math.log((k["hit_weight"] + 0.5) / (k["weight"] + 1)) for k in row["k"][1:]]
    direct = [math.inf] * 4
    for sample in model["samples"]:
        i = TIERS.index(sample["tier"])
        d = total(
            ((x - y) / s) ** 2 for x, y, s in zip(values, sample["vector"], model["scale"])
        ) / len(values)
        direct[i] = min(direct[i], d)
    examples = row["exemplars"]
    evidence = [0.45 * math.log(a + 1e-5) + 0.55 * math.log(b + 1e-5) for a, b in examples]
    anchored = row.get("reference_anchor", 0) >= 0.5
    weight = model["weight"] if anchored else 0
    costs = [d + weight * (max(evidence) - e) for d, e in zip(direct, evidence)]
    first, second, *_ = sorted(range(4), key=costs.__getitem__)
    guard = model.get("conservative_disagreement") and anchored
    close = list(map(max, zip(*examples[:2])))
    high, maximum = examples[2:]
    weak = guard and first < 2 and all(max(h, m) > c for h, m, c in zip(high, maximum, close))
    if (first >= 2 or weak) and model.get("distant") and anchored:
        threshold = model["distant"]["threshold"]
        score = distant_score(row, values, model["distant"])
        tier = "High" if score > threshold else "Max"
        conflict = (
            guard and tier == "High" and all(m > max(h, c) for h, m, c in zip(high, maximum, close))
        )
        return dict(
            tier="Max" if conflict else tier,
            decision_score=score,
            threshold=threshold,
            reason="conservative_disagreement" if conflict or weak else "distant_sketch",
        )
    return dict(
        tier=TIERS[first],
        reason="calibrated_sketch" if weight else "pair_sketch",
        margin=costs[second] - costs[first],
        cost_by_tier=dict(zip(TIERS, costs)),
    )


if __name__ == "__main__":
    print(json.dumps(decide(*json.load(sys.stdin))))
