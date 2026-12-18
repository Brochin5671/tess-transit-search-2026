"""Score the fresh test (RULES.md, "Fresh test"): recovery as found/total with a 95%
Clopper-Pearson interval, and false alarms on sets A, B and C, all at the frozen threshold."""
import json
import os

from scipy.stats import beta

import lib

ROOT = lib.ROOT
THR = json.load(open(os.path.join(ROOT, "results", "threshold.json")))["threshold"]


def load(mode):
    return [json.loads(x) for x in open(os.path.join(ROOT, "results", f"{mode}.jsonl"))]


def ci(k, n):
    """95% Clopper-Pearson interval for k successes in n trials."""
    lo = beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0
    hi = beta.ppf(0.975, k + 1, n - k) if k < n else 1.0
    return lo, hi


def fmt(k, n):
    lo, hi = ci(k, n)
    return f"{k}/{n} ({100 * k / n:.1f}%, 95% interval {100 * lo:.1f}% to {100 * hi:.1f}%)"


def recovery(mode):
    """Planets with expected SNR of 10 or more, and which of them pass."""
    out = []
    for x in load(mode):
        if "signals" not in x or x["expected_snr"] < 10:
            continue
        for r in x["signals"]:
            lib.rescore(r, THR)
        r = x["signals"][x["match"]] if x["match"] is not None else None
        ok = r is not None and not r["outcome"].startswith("rejected")
        why = "passes" if ok else (r["outcome"] if r else "not found at the catalogue period")
        out.append((x["toi"], x["expected_snr"], ok, why))
    return out


def false_alarms(mode):
    rows = [x for x in load(mode) if "signals" in x]
    k = sum(any(not lib.detection_verdict(r, THR) for r in x["signals"]) for x in rows)
    return k, len(rows)


def main():
    old, new = recovery("known"), recovery("known_b")
    old_tics = {x["tic"] for x in load("known")}
    overlap = old_tics & {x["tic"] for x in load("known_b")}
    lines = [f"# Fresh test, threshold {THR}", "",
             f"Overlap between the two known-planet sets: {len(overlap)} stars.", "",
             "## Known-planet recovery (expected SNR of 10 or more; mark 90%)", "",
             "| Set | Recovered |", "|---|---|",
             f"| Earlier set (used while the method was changed) | {fmt(sum(o[2] for o in old), len(old))} |",
             f"| **Fresh set (never seen)** | **{fmt(sum(o[2] for o in new), len(new))}** |",
             f"| Both together | {fmt(sum(o[2] for o in old + new), len(old + new))} |", "",
             "Fresh-set planets not recovered:", ""]
    lines += [f"- TOI-{t} (expected SNR {s:.1f}): {w}" for t, s, ok, w in new if not ok] or ["- none"]
    lines += ["", "## False alarms on inverted light curves (mark: at most 1%)", "",
              "| Set | Role | Stars with a false alarm |", "|---|---|---|"]
    for mode, role in (("invert", "A, set the threshold"), ("invert_b", "B, first check"),
                       ("invert_c", "**C, fresh check**")):
        k, n = false_alarms(mode)
        lines.append(f"| {mode} | {role} | {fmt(k, n)} |")
    text = "\n".join(lines) + "\n"
    open(os.path.join(ROOT, "results", "fresh_test.md"), "w").write(text)
    print(text)


if __name__ == "__main__":
    main()
