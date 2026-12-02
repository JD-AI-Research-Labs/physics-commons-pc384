"""Exact rational SLD checks and independent finite-Fock generator checks."""
from fractions import Fraction as F
from itertools import product
from math import sqrt


def solve(matrix, target):
    rows = [list(row) + [entry] for row, entry in zip(matrix, target)]
    for column in range(len(rows)):
        pivot = next(i for i in range(column, len(rows)) if rows[i][column])
        rows[column], rows[pivot] = rows[pivot], rows[column]
        scale = rows[column][column]
        rows[column] = [val / scale for val in rows[column]]
        for i, row in enumerate(rows):
            if i != column:
                scale = row[column]
                rows[i] = [a - scale * b for a, b in zip(row, rows[column])]
    return [row[-1] for row in rows]


def check_sld(amplitude, squeeze, bath):
    eta = amplitude ** 2
    # Rational cosh and sinh of twice the input squeezing.
    ref = (squeeze + 1 / squeeze) / 2
    corr = (squeeze - 1 / squeeze) / 2
    energy = (ref - 1) / 2
    noise = 2 * bath + 1
    v = eta * ref + (1 - eta) * noise
    d = amplitude * corr
    matrix = [
        [v*v - 1, d*d, 2*v*d],
        [d*d, ref*ref - 1, 2*ref*d],
        [v*d, ref*d, v*ref + d*d + 1],
    ]
    derivative = [ref - noise, F(0), corr/(2*amplitude)]
    x, y, z = solve(matrix, derivative)
    sld_qfi = derivative[0] * x + 2 * derivative[2] * z

    # Optimize the independently derived quadratic purification cost.
    cost_zero = (2*bath+1)*energy + bath
    cost_curvature = 1 + (1-eta)*cost_zero
    squared_linear_half = (1-eta)*bath*(bath+1)*(2*energy+1)**2
    purification_qfi = (cost_zero-squared_linear_half/cost_curvature)/(eta*(1-eta))
    closed_qfi = ((1-eta)*energy**2 + (1+2*eta*bath)*energy + eta*bath) / (
        eta*(1-eta)*cost_curvature)
    assert x == y == -ref/(2*cost_curvature*(1-eta))
    assert z == corr*(1+eta)/(4*amplitude*cost_curvature*(1-eta))
    assert sld_qfi == purification_qfi == closed_qfi
    return sld_qfi


def check_fock(amplitude, bath, rotation, cutoff=145):
    sine = sqrt(1-amplitude**2)
    k = rotation*sine
    # Signal has coherence between 0 and 2, detecting any omitted <a^2> term.
    signal = [1/1.5, 1j/1.5, -0.5/1.5]
    energy = sum(n*abs(psi)**2 for n, psi in enumerate(signal))
    weights = [(bath/(bath+1))**(j/2) for j in range(cutoff)]
    norm = sqrt(sum(w*w for w in weights))
    weights = [w/norm for w in weights]
    tangent = {}

    def add(key, val):
        if val:
            tangent[key] = tangent.get(key, 0) + val

    for n, psi in enumerate(signal):
        for j, weight in enumerate(weights):
            w = psi * weight
            # Apply G_lambda / i to |n,j,j> using six ladder terms.
            add((n+1,j-1,j), w*sqrt((n+1)*j))
            add((n-1,j+1,j), -w*sqrt(n*(j+1)))
            add((n+1,j,j+1), -k*w*sqrt((n+1)*(j+1)))
            add((n-1,j,j-1), k*w*sqrt(n*j))
            add((n,j+1,j+1), rotation*amplitude*w*(j+1))
            add((n,j-1,j-1), -rotation*amplitude*w*j)
    variance = sum(abs(v)**2 for v in tangent.values())
    contracted_norm = sqrt(sum(abs(sum(
        w*tangent.get((n,j,j), 0) for j, w in enumerate(weights)
    ))**2 for n in range(len(signal)+1)))
    cost_zero = (2*bath+1)*energy + bath
    expected = (cost_zero-2*k*sqrt(bath*(bath+1))*(2*energy+1)
                +rotation**2*(1+sine**2*cost_zero))
    return abs(variance-expected), contracted_norm


def main():
    grid = list(product([F(1,20), F(1,2), F(3,4), F(19,20)],
                        [F(11,10), F(2), F(5), F(20)],
                        [F(1,100), F(1,4), F(1), F(7)]))
    for sample in grid:
        check_sld(*sample)
    print(f"Exact SLD system vs minimized purification QFI: {len(grid)} rational triples passed")
    print("Sample with sqrt(eta)=1/2, exp(2*r)=2, bath=1:",
          check_sld(F(1,2), F(2), F(1)))
    fock_grid = product((0.2, 0.7, 0.99), (0.1, 0.5, 1.5), (-1.1, 0.0, 0.38, 1.7))
    errs = [check_fock(*sample) for sample in fock_grid]
    max_cost = max(v[0] for v in errs)
    max_cross = max(v[1] for v in errs)
    print(f"Fock contraction on coherent signal superposition: {len(errs)} triples, 145 pair occupations")
    print(f"Max absolute error in generator second moment: {max_cost:.3g}")
    print(f"Max norm of environment-contracted derivative: {max_cross:.3g}")
    assert max_cost < 1e-10 and max_cross < 1e-10
    print("PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that all verification checks are enabled.")
    main()
