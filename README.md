# residue-envelope

Bound how many terms of an arithmetic progression survive a set of modular
exclusions, without knowing the starting value or iterating over every
term. Python 3.9+, standard library only. Copy `residue_envelope.py` into
your project.

```python
>>> from residue_envelope import bounds
>>> bounds(120, [(3, [0]), (5, [1, 2])])
(48, 48)
>>> rules = [(m, [0, 1]) for m in (7, 11, 13, 17, 19, 23)]
>>> bounds(100000, rules, step=-29)
(34893, 36436)
>>> bounds(100000, rules, extra=range(1, 301))
(35165, 36128)

```

The inclusive lower and upper bounds hold for **every** integer start.
Each rule specifies a modulus and its forbidden residues. Negative or
duplicate residues are normalized per rule. Moduli must exceed one, be
pairwise coprime, and be coprime to the nonzero integer step. Moduli need
not be prime. The method tracks counts of excluded classes, not their
positions. The endpoints of the returned interval need not be attainable.

## Why the bounds hold

One complete period has exactly the product of the numbers of allowed
residues, by the Chinese remainder theorem. Remove whole periods and, when
shorter, bound the missing suffix of one last period instead.

For the remaining length, keep density intervals at dyadic thresholds plus
the requested length and any optional positive integer thresholds. Each
interval applies to *all* lengths at least its threshold. On adding a
modulus m, each excluded residue removes a disjoint subprogression with
step multiplied by m, still coprime to all earlier moduli. At length n its
size lies between (n − m + 1) / m and (n + m − 1) / m. For n at least
threshold t, divide these expressions by n and use t in place of n to
obtain uniform lower and upper density factors. The child has length at
least floor(t / m), so its previous-stage rate interval is available at
the largest threshold not exceeding that floor. If none exists, fall back
to zero as the new lower density and keep the old upper density.
All arithmetic is integer with conservative outward rounding.

For M rules and K thresholds the density pass uses O(M K log K) arithmetic
operations and O(K) additional table entries. The modulus product can be
large, so bit costs vary. A denser grid or larger integer `scale` may
tighten the interval. Very short inputs or heavily filtered progressions
can have loose bounds. This is a counting envelope, not a witness finder.

Run `python -B -m unittest` and `python -B -m doctest README.md`.
