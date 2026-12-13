# Periodic collisions of quadratic cellular automata over finite fields

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25111269.svg)](https://doi.org/10.5281/zenodo.25111269)

Yitzchak Shmalo

Archived on Zenodo: https://doi.org/10.5281/zenodo.25111269

Current version on Zenodo: https://doi.org/10.5281/zenodo.25164252

## Abstract

Haugland and Omland asked whether a proper lifting, a local rule that induces a bijection on cyclic words of every
admissible length, can have algebraic degree two. Zixuan He showed that it cannot: for every binary local rule of
degree exactly two and diameter k there are two distinct periodic configurations with the same image, with a common
period at most 2^(2k-3). We show that the common period can be taken to divide P(k)^2, where P(k) is the least power
of two that is at least k. This modulus depends only on k and is less than 4k^2, so the induced map on cyclic words
of length n >= k is not injective whenever n is a multiple of P(k)^2, for every such rule at once. The argument extends to a finite field
of characteristic p. A cellular automaton whose local rule is a polynomial of degree exactly two is not injective when
p is odd, and also when p = 2 if the rule contains a product of two distinct variables; the period then divides
P_p(k)^2, with P_p(k) the least power of p that is at least k.

## Files

- `quadratic-cellular-automata-not-injective.tex`, `quadratic-cellular-automata-not-injective.pdf`: the paper.
- `check_collisions.py`: for every binary rule of degree exactly two in at most five variables, finds the least ring
  length at most eight carrying two distinct words with the same image; solves the equations of the periodic
  construction for these rules and for random rules in up to 32 variables and checks that the solutions collide;
  checks the affine-map lemma for all affine maps of F_2^m with m at most 3.
- `check_lengths.py`: for every binary rule of degree exactly two and diameter k at most 5, lists the ring lengths
  n at most 16 at which the induced map on cyclic words is not injective.
- `CHECK.log`: the output of both scripts.

No computation is needed for the proofs. The scripts use Python 3 and its standard library:

```
python3 check_collisions.py
python3 check_lengths.py 16 8
```

The second argument of `check_lengths.py` is the number of worker processes.
