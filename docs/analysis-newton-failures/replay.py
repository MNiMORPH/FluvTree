"""
Replays of the Newton logs under stopping rules that abandon a solve sooner.

    python docs/analysis-newton-failures/replay.py OUT_DIR CASE [CASE ...]

A rule stops a solve at the first iteration where it fires; up to there the solve
is the logged one, so the evaluations spent are exact. A solve that failed in the
log fails sooner under the rule, and the march then does what it did (the part is
halved): the run is unchanged. A solve that converged in the log but that the rule
stops is a change of the run (counted; its cost after that is not known).

Evaluations: residual evaluations (each a width solve and a section); a Jacobian
evaluation counts as one here, though it costs about three (two more width solves).
Rules:
  stall5   max |res| has fallen by less than 10 % over the last 5 iterations
  ls8      an iteration has evaluated 8 trials without one accepted
  ls8+stall5
"""
import os
import pickle
import sys


def evals_of(it):
    return sum(1 for t in it["trials"] if t[0] not in ("neg",)) + \
        (1 if it["trials"] and it["trials"][-1][0] == "ok" else 0)


def stop_at(rec, rule):
    """Number of evaluations when the rule stops the solve, or None."""
    spent = 1
    norms = rec["norms"]
    for i, it in enumerate(rec["iters"]):
        ev = [t for t in it["trials"] if t[0] != "neg"]
        if "ls8" in rule and len(ev) >= 8 and not any(t[0] == "ok" for t in ev[:8]):
            # stops once the eighth evaluated trial fails
            return spent + 8
        spent += evals_of(it)
        if "stall5" in rule and i + 1 >= 5 and len(norms) > i + 1:
            if norms[i + 1] > 0.9 * norms[i + 1 - 5]:
                return spent
    return None


def main():
    out = sys.argv[1]
    for name in sys.argv[2:]:
        log = pickle.load(open(os.path.join(out, name + ".log.pkl"), "rb"))
        tot = sum(r["nres"] for r in log)
        for rule in ("stall5", "ls8", "ls8+stall5"):
            saved, changed, changed_ids = 0, 0, []
            for r in log:
                s = stop_at(r, rule)
                if s is None or s >= r["nres"]:
                    continue
                if r["ok"]:
                    changed += 1
                    changed_ids.append(r["sid"])
                else:
                    saved += r["nres"] - s
            print("case %s rule %-11s: evaluations saved %d of %d (%.0f %%) with the run unchanged;"
                  " converged solves it would stop: %d %s" % (
                      name, rule, saved, tot, 100.0 * saved / tot, changed, changed_ids[:10]))


if __name__ == "__main__":
    main()
