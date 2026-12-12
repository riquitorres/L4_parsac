"""Differential evolution that can stop after any generation and resume later (for short HPC jobs).

The algorithm is parsac.optimize.desolver.solve (parsac 2.2.1), unchanged step for step, plus:
  * a checkpoint (.npz) written after the initial population and after every generation: population, fitness,
    best index, generation number and the random generator state, so a resumed run continues exactly where it
    stopped, without re-evaluating the population;
  * a wall-time budget: after each generation, if the next one would not fit in the budget, the state is saved
    and solve() returns None ("paused"). Run it again with the same checkpoint to continue.
  * a resumable initial population (2026-12-12): the members are evaluated one by one (all at once on the pool),
    members already evaluated in an earlier job (known: {index: lnl}, read from the results database) are not run
    again, and if init_deadline (seconds) passes before all are done, solve() returns None without a checkpoint;
    the caller keeps the population (.init.npy) so the next job finishes the remaining members.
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


async def evaluate_population(fn, population, known=None, deadline=None, logger=None):
    """Fitness of the initial population: members in known ({index: lnl}) are taken as they are; the others are
    evaluated concurrently, one call of fn per member. Returns the fitness array, or None if deadline (seconds) passed
    first (the members finished by then are in the results database)."""
    import asyncio
    logger = logger or logging.getLogger(__name__)
    known = known or {}
    fitness = np.full(population.shape[0], -np.inf)
    for i, v in known.items():
        fitness[i] = v if v is not None and np.isfinite(v) else -np.inf
    todo = [i for i in range(population.shape[0]) if i not in known]
    logger.info(f"Population: {len(known)} members already evaluated in earlier jobs, {len(todo)} to evaluate")
    if not todo:
        return fitness
    tasks = {asyncio.ensure_future(fn(population[i:i + 1])): i for i in todo}
    t0 = time.monotonic(); last = t0
    pending = set(tasks)
    while pending:
        left = None if deadline is None else deadline - (time.monotonic() - t0)
        if left is not None and left <= 0:
            break
        step = 600. if left is None else min(600., left)
        done, pending = await asyncio.wait(pending, timeout=step, return_when=asyncio.ALL_COMPLETED)
        for t in done:
            fitness[tasks[t]] = float(np.asarray(t.result())[0])
        n_done = len(todo) - len(pending)
        if pending and time.monotonic() - last >= 590:
            logger.info(f"  {time.strftime('%H:%M:%S')} population: {n_done}/{len(todo)} evaluated")
            last = time.monotonic()
    for t in pending:
        t.cancel()
    if pending:
        logger.info(f"Time budget reached with {len(pending)} of {len(todo)} members still running; "
                    "they are evaluated again in the next job")
        return None
    return fitness


async def solve(fn, minbounds, maxbounds, *, initial_population, checkpoint, budget=None, F=0.5, CR=0.9,
                maxgen=500, reltol=0.01, abstol=1e-8, ftol=np.inf, random_ancestor=True, ndiffvector=1,
                logger=None, enforce_bounds=True, rng=None, callback=None, known_fn=None, time_left=None):
    """As desolver.solve; returns the best vector, or None if paused for the wall-time budget (seconds).
    callback(igen) is called after each generation (and after the initial population) with the TOTAL generation
    number, also after a resume.
    known_fn(values, generation) -> {index: lnl}: members of values already evaluated in an earlier job (results
    database). time_left() -> seconds this job may still spend on evaluations (None = no limit); when it runs out in
    the middle of a population, solve() returns None and the next job continues that population (the trial vectors
    and the generator state are kept in <checkpoint stem>.trials.npz)."""
    async def evaluate(values, generation):
        known = known_fn(values, generation) if known_fn is not None else {}
        return await evaluate_population(fn, values, known, None if time_left is None else time_left(), logger)
    trials_file = Path(str(checkpoint).replace(".de.npz", "") + ".trials.npz")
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
        fitness = await evaluate(population, 0)
        if fitness is None:
            return None                           # paused inside the initial population (no checkpoint yet)
        tgen = time.monotonic() - tg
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
        resumed = False
        if trials_file.is_file():
            tf = np.load(trials_file, allow_pickle=False)
            if int(tf["igen"]) == igeneration and tf["trials"].shape == population.shape:
                trials = np.array(tf["trials"]); rng.bit_generator.state = json.loads(str(tf["rng"])); resumed = True
                logger.info(f"Continuing generation {igeneration + 1} from {trials_file}")
        if not resumed:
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
            tmp = Path(str(trials_file) + ".tmp.npz")
            np.savez(tmp, trials=trials, igen=igeneration, rng=json.dumps(rng.bit_generator.state))
            tmp.replace(trials_file)
        trial_fitnesses = await evaluate(trials, igeneration + 1)
        if trial_fitnesses is None:
            return None                           # paused inside this generation: trials kept in trials_file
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
        trials_file.unlink(missing_ok=True)
        if ready:
            logger.info("Optimization complete: parameter and fitness ranges within tolerance.")
            break
    else:
        logger.warning(f"No convergence within the maximum {maxgen} generations.")
        _save(checkpoint, population, fitness, ibest, maxgen, rng, True, npop)
    return population[ibest]
