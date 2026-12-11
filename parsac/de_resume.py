"""Differential evolution that can stop after any generation and resume later (for short HPC jobs).

The algorithm is parsac.optimize.desolver.solve (parsac 2.2.1), unchanged step for step, plus:
  * a checkpoint (.npz) written after the initial population and after every generation: population, fitness,
    best index, generation number and the random generator state, so a resumed run continues exactly where it
    stopped, without re-evaluating the population;
  * a wall-time budget: after each generation, if the next one would not fit in the budget, the state is saved
    and solve() returns None ("paused"). Run it again with the same checkpoint to continue.
The checkpoint stores 'done' = True when the run converged or reached maxgen.
"""
import json
import logging
import time
from pathlib import Path

import numpy as np


def _save(path, population, fitness, ibest, igen, rng, done, npop_target, tgen=-1.0):
    tmp = Path(str(path) + ".tmp.npz")
    np.savez(tmp, population=population, fitness=fitness, ibest=ibest, igen=igen, done=done,
             npop=npop_target, tgen=float(tgen if tgen is not None else -1.0),
             rng=json.dumps(rng.bit_generator.state))
    tmp.replace(path)


def load_state(path):
    d = np.load(path, allow_pickle=False)
    return dict(population=d["population"], fitness=d["fitness"], ibest=int(d["ibest"]), igen=int(d["igen"]),
                done=bool(d["done"]), rng=json.loads(str(d["rng"])),
                tgen=float(d["tgen"]) if "tgen" in d and float(d["tgen"]) > 0 else None)


async def solve(fn, minbounds, maxbounds, *, initial_population, checkpoint, budget=None, F=0.5, CR=0.9,
                maxgen=500, reltol=0.01, abstol=1e-8, ftol=np.inf, random_ancestor=True, ndiffvector=1,
                logger=None, enforce_bounds=True, rng=None, callback=None):
    """As desolver.solve; returns the best vector, or None if paused for the wall-time budget (seconds).
    callback(igen) is called after each generation (and after the initial population) with the TOTAL generation
    number, also after a resume."""
    t0 = time.monotonic()
    logger = logger or logging.getLogger(__name__)
    rng = rng or np.random.default_rng()
    minbounds, maxbounds = np.broadcast_arrays(np.asarray(minbounds, float), np.asarray(maxbounds, float))
    checkpoint = Path(checkpoint)

    if checkpoint.is_file():
        st = load_state(checkpoint)
        population, fitness, ibest, igen0 = st["population"], st["fitness"], st["ibest"], st["igen"]
        tgen = st["tgen"]
        if population.shape[1:] != minbounds.shape:
            raise SystemExit(f"{checkpoint} has {population.shape[1]} parameters, this run {minbounds.size}: "
                             "delete it (or use --fresh) to start a new optimization")
        rng.bit_generator.state = st["rng"]
        npop = population.shape[0]
        logger.info(f"Resuming from {checkpoint}: generation {igen0}, population {npop}, "
                    f"best lnl {fitness[ibest]:.4g}")
        if st["done"]:
            logger.info("Checkpoint says the optimization is complete.")
            return population[ibest]
    else:
        population = np.array(initial_population, dtype=np.float64)
        npop = population.shape[0]
        logger.info(f"Population size: {npop}")
        logger.info("Evaluating initial population")
        tg = time.monotonic()
        fitness = np.asarray(await fn(population), dtype=float)
        tgen = time.monotonic() - tg            # same number of evaluations as a generation
        if not np.isfinite(fitness).any():
            raise Exception("Fitness function returned non-finite values for all members of the initial population.")
        ibest = int(fitness.argmax())
        igen0 = 0
        _save(checkpoint, population, fitness, ibest, 0, rng, False, npop, tgen)
    ancestor = population[ibest]

    def draw(exclude=()):
        excluded = list(exclude)
        while True:
            i = rng.integers(population.shape[0] - len(excluded))
            excluded.sort()
            for oldind in excluded:
                if i >= oldind:
                    i += 1
            yield population[i]
            excluded.append(i)

    def check_ready(igen, nbad):
        currange = population.max(axis=0) - population.min(axis=0)
        curcent = 0.5 * (population.max(axis=0) + population.min(axis=0))
        tol = np.maximum(abstol, np.abs(curcent) * reltol)
        frange = fitness[ibest] - fitness.min()
        logger.info(f"  {time.strftime('%H:%M:%S')} generation {igen} ({(time.monotonic() - t0) / 60:.1f} min): best lnl {fitness[ibest]:.6g}, fitness range {frange:.4g}, "
                    f"parameters within tolerance {(currange <= tol).sum()}/{currange.size}")
        if nbad:
            logger.warning(f"Non-finite fitness for {nbad} of {npop} candidate population members.")
        if callback is not None:
            callback(igen)
        return bool((currange <= tol).all() and frange <= ftol)

    if check_ready(igen0, npop - np.isfinite(fitness).sum()):
        _save(checkpoint, population, fitness, ibest, igen0, rng, True, npop)
        return population[ibest]

    if budget is not None and tgen is not None and tgen > budget:
        logger.warning(f"One generation takes {tgen / 60:.1f} min, longer than the chunk budget "
                       f"({budget / 60:.1f} min left): each chunk will run one generation and overrun. "
                       "Use more nodes or a longer chunk.")
    first = True
    for igeneration in range(igen0, maxgen):
        if budget is not None and tgen is not None and time.monotonic() - t0 + 1.15 * tgen > budget \
                and not (first and tgen > budget):     # a generation longer than any chunk: run it anyway
            logger.info(f"Pausing after generation {igeneration} (wall-time budget {budget / 60:.0f} min; "
                        f"last generation took {tgen / 60:.1f} min). State in {checkpoint}.")
            return None
        tg = time.monotonic()
        logger.info(f"Starting generation {igeneration + 1}")
        trials = population.copy()
        for itarget, trial in enumerate(trials):
            if random_ancestor:
                vectors = draw(exclude=(itarget,))
                ancestor = next(vectors)
            else:
                vectors = draw(exclude=(itarget, ibest))
            delta = np.zeros_like(ancestor)
            for _ in range(ndiffvector):
                delta += next(vectors) - next(vectors)
            mutant = ancestor + F * delta
            cross = rng.random(mutant.shape) < CR
            if not np.any(cross):
                cross[rng.integers(cross.size)] = True
            np.putmask(trial, cross, mutant)
            while enforce_bounds:
                too_small = trial < minbounds
                too_large = trial > maxbounds
                if not (too_small.any() or too_large.any()):
                    break
                trial[too_small] += 2 * (minbounds - trial)[too_small]
                trial[too_large] -= 2 * (trial - maxbounds)[too_large]

        trial_fitnesses = await fn(trials)
        for itarget, (trial, trial_fitness) in enumerate(zip(trials, trial_fitnesses)):
            if trial_fitness >= fitness[itarget]:
                population[itarget, ...] = trial
                fitness[itarget] = trial_fitness
                if trial_fitness > fitness[ibest]:
                    ibest = itarget
        ancestor = population[ibest]
        tgen = time.monotonic() - tg
        first = False
        ready = check_ready(igeneration + 1, npop - np.isfinite(trial_fitnesses).sum())
        _save(checkpoint, population, fitness, ibest, igeneration + 1, rng, ready, npop, tgen)
        if ready:
            logger.info("Optimization complete: parameter and fitness ranges within tolerance.")
            break
    else:
        logger.warning(f"No convergence within the maximum {maxgen} generations.")
        _save(checkpoint, population, fitness, ibest, maxgen, rng, True, npop)
    return population[ibest]
