"""Refine output reconstruction at fixed integrator accuracy and full RHS."""
import json
from pathlib import Path

from collision_probe import measure

samples = (13, 25, 49, 97)
rows = [{"samples": n, **measure("auto", 1e-8, samples=n)} for n in samples]
for a,b in zip(rows, rows[1:]):
    assert b["residual_envelope"] < a["residual_envelope"]
    assert b["residual_envelope"] > b["max_sample_error"]
    assert b["nlu"] == a["nlu"] and b["njev"] == a["njev"]
# DOP853 may evaluate additional dense-output stages depending on requested times.
Path(__file__).with_name("SAMPLING.json").write_text(json.dumps(rows,indent=2)+"\n")
