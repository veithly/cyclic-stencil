# Cyclic stencil

A dependency-free Python 3.10+ library that certifies lower bounds on
weighted sums of shifts of one smooth periodic profile. Example: given
directional response data on a uniform mesh, bound the worst response
of a collection of sensors over all rotations. MIT licensed.

Supply lower samples for f at equally spaced points i/N, a bound C
on the absolute second derivative **in turns** over a full period, and
(shift in turns, weight) pairs. All inputs must be integers or exact
fractions. The method assumes f has period one and is twice continuously
differentiable. Negative weights are unsupported. It does not establish
the input bounds for you.

    >>> from cyclic_stencil import enclose
    >>> from fractions import Fraction as F
    >>> y = [F(i, 4)**2 * (1-F(i, 4))**2 for i in range(4)]
    >>> out = enclose(y, [(0, 1), (F(1, 2), 1)], 2)
    >>> out.lower
    Fraction(1, 32)
    >>> out.shift_error
    Fraction(0, 1)

Linear interpolation in a cell of length 1/N costs at most
C b(1-b)/(2 N²) at fractional coordinate b by Taylor's theorem.
The shift error is the sum of these weighted costs. The second
interpolation, from discrete totals to all rotations, costs at most
C times total weight divided by 8 N². Subtracting both from the
smallest stencil sum gives a rigorous lower bound, conditional on
the supplied information. The grid index is not asserted to be the
true minimizer. With T terms and S occupied bins, cost is O(T + NS)
rational operations and O(N) auxiliary space.

Run: python -m unittest -q and python -m doctest README.md
