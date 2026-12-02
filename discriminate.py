"""Finite energy-constrained adaptive Bayes tester for PC-384 (see discrimination.md)."""

import argparse
from dataclasses import dataclass
import math
from fractions import Fraction

import cvxpy as cp
import numpy as np
from scipy.stats import binom, nbinom


def capped_choi(eta, bath, input_cap, output_cap):
    """Unnormalized input-first Choi matrix, with high output numbers sent to vacuum."""
    gain = 1 + (1 - eta) * bath
    transmission = eta / gain
    inputs, outputs = input_cap + 1, output_cap + 1
    matrix = np.zeros((inputs * outputs, inputs * outputs))
    for lost in range(inputs):
        input_digits = np.arange(lost, inputs)
        survivors = input_digits - lost
        loss_prob = binom.pmf(survivors, input_digits, transmission)
        # Each fixed pair of loss and amplifier Kraus indices yields one Choi vector.
        for added in range(outputs):
            mask = survivors + added < outputs
            if not np.any(mask):
                continue
            gain_prob = nbinom.pmf(added, survivors[mask] + 1, 1 / gain)
            vector = np.sqrt(loss_prob[mask] * gain_prob)
            indices = input_digits[mask] * outputs + survivors[mask] + added
            matrix[np.ix_(indices, indices)] += np.outer(vector, vector)
        # Only diagonal input matrix units have nonzero trace in the omitted tail.
        tail = nbinom.sf(output_cap - survivors, survivors + 1, 1 / gain)
        indices = input_digits * outputs
        matrix[indices, indices] += loss_prob * tail
    return matrix


@dataclass
class FiniteResult:
    error: float
    energies: tuple
    residual: float
    min_eigenvalue: float
    side: int


def solve(eta0, eta1, bath, budget, input_caps, output_caps):
    if not (0 <= eta0 <= eta1 <= 1 and math.isfinite(bath) and bath >= 0
            and math.isfinite(budget) and budget >= 0):
        raise ValueError("Require 0 ≤ eta0 ≤ eta1 ≤ 1 and finite nonnegative bath and budget.")
    if not input_caps or len(input_caps) != len(output_caps) or min(*input_caps, *output_caps) < 0:
        raise ValueError("Supply equal nonempty lists of nonnegative photon cutoffs.")

    # All channel and constraint matrices are real. Conjugate averaging of any
    # complex feasible tester gives a real symmetric one with identical cost.
    prefixes = [np.ones((1, 1)), np.ones((1, 1))]
    costs = [0, 0]
    conditions = []
    causal_conditions = []
    positive_variables = []
    previous = None
    for in_cap, out_cap in zip(input_caps, output_caps):
        dim_a, dim_b = in_cap + 1, out_cap + 1
        hist = prefixes[0].shape[0]
        block = cp.Variable((hist * dim_a, hist * dim_a), symmetric=True)
        positive_variables.append(block)
        conditions.append(block >> 0)
        reduced = cp.partial_trace(block, (hist, dim_a), axis=1)
        causal_conditions.append(reduced == (np.ones((1, 1)) if previous is None else previous))
        for i, eta in enumerate((eta0, eta1)):
            observable = np.kron(prefixes[i], np.diag(np.arange(dim_a)))
            costs[i] = costs[i] + cp.sum(cp.multiply(observable, block))
            channel = capped_choi(eta, bath, in_cap, out_cap)
            prefixes[i] = np.kron(prefixes[i], channel)
        previous = cp.kron(block, np.eye(dim_b))

    side = prefixes[0].shape[0]
    decisions = [cp.Variable((side, side), symmetric=True) for _ in range(2)]
    positive_variables.extend(decisions)
    conditions.extend(decision >> 0 for decision in decisions)
    causal_conditions.append(sum(decisions) == previous)
    conditions.extend(causal_conditions)
    conditions.extend(cost <= budget for cost in costs)
    error = sum(cp.sum(cp.multiply(decisions[1-i], prefixes[i])) for i in range(2)) / 2
    problem = cp.Problem(cp.Minimize(error), conditions)
    problem.solve(solver=cp.SCS, eps=1e-8, max_iters=100000)
    if problem.status != cp.OPTIMAL:
        raise RuntimeError(f"SCS status {problem.status}; no numerical optimum reported.")
    energies = tuple(float(cost.value) for cost in costs)
    residual = max(max(float(np.max(c.violation())) for c in causal_conditions),
                   max(0.0, max(energies) - budget))
    min_eig = min(np.linalg.eigvalsh(var.value)[0] for var in positive_variables)
    if residual > 2e-6 or min_eig < -2e-6:
        raise RuntimeError(f"Unacceptable numerical residuals: {residual}, {min_eig}")
    return FiniteResult(float(error.value), energies, residual, float(min_eig), side)


def clip_disturbance(energy, cap):
    probability = min(1.0, energy / (cap + 1))
    return min(1.0, math.sqrt(probability) + probability / 2)


def truncation_errors(budget, bath, input_caps, output_caps):
    """Disturbance and energy excess for the exact finite tester program."""
    distance = excess = 0.0
    for k, m in zip(input_caps, output_caps):
        excess += k * distance
        distance += clip_disturbance(budget, k) + clip_disturbance(max(budget, bath), m)
    return distance, excess


def truncation_gap(budget, bath, input_caps, output_caps):
    if budget <= 0:
        raise ValueError("The dilution bound here is stated for positive budget.")
    distance, excess = truncation_errors(budget, bath, input_caps, output_caps)
    return distance + 0.5 * (excess / (budget + excess))


def endpoint_probe_error(energy, vacuum_prob, one_prob):
    """Independent Helstrom error for sqrt(1-E)|00>+sqrt(E)|11>, replacer vs identity."""
    p = min(1.0, energy)
    # The pure identity output minus the product replacer state has one
    # positive eigenvalue; its only positive block is spanned by |00>, |11>.
    a, d = (1-p)*(1-vacuum_prob), p*(1-one_prob)
    positive = (a+d+math.sqrt((a-d)**2+4*p*(1-p)))/2
    return (1-positive)/2


def self_test():
    for eta in (0, 0.37, 1):
        for k, m in ((3, 1), (2, 5), (0, 2)):
            j = capped_choi(eta, 0.7, k, m)
            red = j.reshape(k+1, m+1, k+1, m+1).trace(axis1=1, axis2=3)
            assert np.max(np.abs(red-np.eye(k+1))) < 5e-14
            assert np.linalg.eigvalsh(j)[0] > -5e-14
    endpoint = solve(0, 1, 1, 0.2, [1], [4])
    witness = endpoint_probe_error(0.2, 0.5 + 0.5**5, 0.25)
    assert abs(endpoint.error - witness) < 1e-7
    print(f"One use, endpoint pair, caps 1/4: SDP {endpoint.error:.9f}, Helstrom probe {witness:.9f}")
    # No signal photons allowed in these finite input spaces. Both output
    # distributions are classical; identity sends vacuum with certainty.
    vac = solve(0, 1, 1, 0.5, [0, 0], [1, 2])
    analytic = 0.5 * (0.5+0.5**2) * (0.5+0.5**3)
    assert abs(vac.error - analytic) < 1e-7
    print(f"Two vacuum rounds, output caps 1/2: SDP {vac.error:.9f}, classical {analytic:.9f}")
    adaptive = solve(0.15, 0.85, 0.4, 0.5, [1, 1], [1, 1])
    one = solve(0.15, 0.85, 0.4, 0.5, [1], [1])
    assert 0 < adaptive.error < one.error < 0.5
    print(f"Two adaptive rounds, interior pair, caps 1: SDP {adaptive.error:.9f}; one round {one.error:.9f}")
    print(f"Energy sums under hypotheses: {adaptive.energies[0]:.9f}, {adaptive.energies[1]:.9f}")
    print(f"Max affine residual {adaptive.residual:.2e}; minimum PSD eigenvalue {adaptive.min_eigenvalue:.2e}")
    for base in (100, 10000, 1000000):
        caps = [base**3, base]
        g = truncation_gap(0.5, 0.4, caps, caps)
        print(f"Analytic gap bound, n=2, base {base}: {g:.7f} (SDP at these sizes not run)")
    # Exact full-space bracket for a small positive budget, independent of SCS.
    # Two thermal returns with means 3/4 and 1/4 have their likelihood crossing
    # between zero and one total photons. See the vacuum argument in the proof.
    vac_error = (Fraction(4, 7)**2 + 1-Fraction(4, 5)**2)/2
    energy = Fraction(1, 20000)
    root_n_energy = Fraction(1, 100)
    assert root_n_energy**2 == 2*energy
    assert (Fraction(5, 7)**2 < 1 < Fraction(5, 7)**2*Fraction(15, 7))
    assert vac_error == Fraction(841, 2450)
    lower = vac_error - root_n_energy - energy/2
    print(f"Exact full-space bracket, n=2, eta=(1/4,3/4), bath=1, N=1/20000: [{lower}, {vac_error}]")
    print("PASS")


def caps(value):
    return [int(x) for x in value.split(",")]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--eta0", type=float, default=0.15)
    parser.add_argument("--eta1", type=float, default=0.85)
    parser.add_argument("--bath", type=float, default=0.4)
    parser.add_argument("--budget", type=float, default=0.5)
    parser.add_argument("--input-caps", type=caps, default=[1, 1])
    parser.add_argument("--output-caps", type=caps, default=[1, 1])
    args = parser.parse_args()
    if args.self_test:
        if not __debug__:
            raise RuntimeError("Run self-tests without -O.")
        self_test()
    else:
        ans = solve(args.eta0, args.eta1, args.bath, args.budget, args.input_caps, args.output_caps)
        print(f"Finite SDP estimate: {ans.error:.10f} (floating point, matrix side {ans.side})")
        print(f"Energy sums: {ans.energies}; max affine residual: {ans.residual:.3g}; minimum eigenvalue: {ans.min_eigenvalue:.3g}")
        if args.budget > 0:
            print(f"Proved truncation gap for an exact finite optimum: {truncation_gap(args.budget,args.bath,args.input_caps,args.output_caps):.8g}")
