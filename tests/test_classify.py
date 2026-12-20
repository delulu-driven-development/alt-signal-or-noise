import numpy as np

from src.alignment.classify import bb_sf, fit_betabinom


def test_fit_recovers_rate_and_overdispersion():
    rng = np.random.default_rng(0)
    depth = np.full(200, 1000)
    rates = rng.beta(2, 98, size=200)  # mean 0.02, between-sample spread
    alt = rng.binomial(depth, rates)
    p, rho = fit_betabinom(alt, depth)
    assert abs(p - 0.02) < 0.004
    assert 0.003 < rho < 0.03


def test_binomial_data_gives_tiny_overdispersion():
    rng = np.random.default_rng(1)
    depth = np.full(100, 2000)
    alt = rng.binomial(depth, 0.01)
    _, rho = fit_betabinom(alt, depth)
    assert rho < 1e-3


def test_het_variant_far_above_background():
    assert bb_sf(500, 1000, 0.02, 0.01) < 1e-10
    assert bb_sf(20, 1000, 0.02, 0.01) > 0.3
