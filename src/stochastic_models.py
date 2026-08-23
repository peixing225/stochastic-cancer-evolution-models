"""Stochastic models of mutation accumulation and clonal selection."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.random import Generator


@dataclass(frozen=True)
class AbsorptionSummary:
    """Summary statistics from repeated extinction/fixation simulations."""

    simulations: int
    extinction_events: int
    fixation_events: int
    extinction_probability: float
    fixation_probability: float
    mean_fixation_time: float


def simulate_mutation_count(
    mutation_rate: float,
    duration: float,
    division_rate: float,
    rng: Generator,
) -> int:
    """Simulate the total mutations accumulated during stochastic divisions.

    Divisions follow a Poisson process with mean ``division_rate * duration``.
    Each division independently introduces a Poisson-distributed number of
    mutations with mean ``mutation_rate``.
    """
    if mutation_rate < 0 or duration < 0 or division_rate < 0:
        raise ValueError("Rates and duration must be non-negative")

    divisions = rng.poisson(division_rate * duration)
    if divisions == 0:
        return 0
    return int(rng.poisson(mutation_rate, size=divisions).sum())


def estimate_mean_mutations(
    mutation_rate: float,
    duration: float,
    division_rate: float,
    simulations: int,
    rng: Generator,
) -> float:
    """Estimate mean mutation burden across independent simulations."""
    if simulations <= 0:
        raise ValueError("simulations must be positive")
    counts = [
        simulate_mutation_count(mutation_rate, duration, division_rate, rng)
        for _ in range(simulations)
    ]
    return float(np.mean(counts))


def prob_mutant_differentiation(mutants: int, population_size: int) -> float:
    """Return the probability that differentiation removes a mutant cell."""
    _validate_population(mutants, population_size)
    return mutants / population_size


def prob_mutant_division(
    mutants: int,
    population_size: int,
    relative_fitness: float,
) -> float:
    """Return the probability that a dividing cell belongs to the mutant clone."""
    _validate_population(mutants, population_size)
    if relative_fitness <= 0:
        raise ValueError("relative_fitness must be positive")
    wild_type = population_size - mutants
    return mutants * relative_fitness / (mutants * relative_fitness + wild_type)


def simulate_selected_moran_process(
    initial_mutants: int,
    population_size: int,
    differentiation_rate: float,
    relative_fitness: float,
    duration: float,
    rng: Generator,
) -> tuple[np.ndarray, np.ndarray]:
    """Simulate a selected Moran-style process for a fixed duration."""
    _validate_model_parameters(
        initial_mutants,
        population_size,
        differentiation_rate,
        relative_fitness,
    )
    if duration < 0:
        raise ValueError("duration must be non-negative")

    time = 0.0
    mutants = initial_mutants
    times = [time]
    trajectory = [mutants]

    while time < duration and 0 < mutants < population_size:
        time += rng.exponential(1 / (population_size * differentiation_rate))
        if time > duration:
            break
        mutants = _moran_step(mutants, population_size, relative_fitness, rng)
        times.append(time)
        trajectory.append(mutants)

    return np.asarray(times), np.asarray(trajectory)


def simulate_until_absorption(
    initial_mutants: int,
    population_size: int,
    differentiation_rate: float,
    relative_fitness: float,
    rng: Generator,
) -> tuple[int, float]:
    """Simulate until the mutant clone becomes extinct or reaches fixation."""
    _validate_model_parameters(
        initial_mutants,
        population_size,
        differentiation_rate,
        relative_fitness,
    )
    time = 0.0
    mutants = initial_mutants

    while 0 < mutants < population_size:
        time += rng.exponential(1 / (population_size * differentiation_rate))
        mutants = _moran_step(mutants, population_size, relative_fitness, rng)
    return mutants, time


def estimate_absorption_statistics(
    simulations: int,
    initial_mutants: int,
    population_size: int,
    differentiation_rate: float,
    relative_fitness: float,
    rng: Generator,
) -> AbsorptionSummary:
    """Estimate extinction, fixation and conditional fixation-time statistics."""
    if simulations <= 0:
        raise ValueError("simulations must be positive")

    fixation_times: list[float] = []
    extinction_events = 0
    for _ in range(simulations):
        final_mutants, absorption_time = simulate_until_absorption(
            initial_mutants,
            population_size,
            differentiation_rate,
            relative_fitness,
            rng,
        )
        if final_mutants == 0:
            extinction_events += 1
        else:
            fixation_times.append(absorption_time)

    fixation_events = len(fixation_times)
    return AbsorptionSummary(
        simulations=simulations,
        extinction_events=extinction_events,
        fixation_events=fixation_events,
        extinction_probability=extinction_events / simulations,
        fixation_probability=fixation_events / simulations,
        mean_fixation_time=float(np.mean(fixation_times)) if fixation_times else np.nan,
    )


def _moran_step(
    mutants: int,
    population_size: int,
    relative_fitness: float,
    rng: Generator,
) -> int:
    """Perform one constant-population birth/differentiation event."""
    mutant_removed = rng.random() < prob_mutant_differentiation(mutants, population_size)
    mutant_divides = rng.random() < prob_mutant_division(
        mutants, population_size, relative_fitness
    )
    return mutants - int(mutant_removed) + int(mutant_divides)


def _validate_population(mutants: int, population_size: int) -> None:
    if population_size <= 0:
        raise ValueError("population_size must be positive")
    if not 0 <= mutants <= population_size:
        raise ValueError("mutants must be between zero and population_size")


def _validate_model_parameters(
    initial_mutants: int,
    population_size: int,
    differentiation_rate: float,
    relative_fitness: float,
) -> None:
    _validate_population(initial_mutants, population_size)
    if differentiation_rate <= 0:
        raise ValueError("differentiation_rate must be positive")
    if relative_fitness <= 0:
        raise ValueError("relative_fitness must be positive")
