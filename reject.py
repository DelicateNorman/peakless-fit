"""Recompute the reference signs, then corrupt individual claims."""

from count import polynomial, bernstein, isolate, check
from copy import deepcopy
from pathlib import Path
import json

a = json.loads(Path(__file__).with_name("cells.json").read_text())
true = isolate(bernstein(polynomial()))
check(a, true)
changes = [a[:-1], a + a[:1], list(reversed(a)), [a[1]] + a[1:]]
for j in range(5):
    for k in range(3):
        test = deepcopy(a)
        test[j][k] += 1
        changes.append(test)
test = deepcopy(a)
test[0][2] = True
changes.append(test)
for rec in changes:
    try:
        check(rec, true)
    except ValueError:
        continue
    raise RuntimeError("false acceptance")
print(len(changes), "rejections and one acceptance")
