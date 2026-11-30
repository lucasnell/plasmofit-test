# Simulation design for the recovery test

The project's goal is an analysis that works better than the current methods
(`CLAUDE.md`, "GOAL"). The test that would show it: simulate from a generator
neither method assumes, fit both, and see which recovers the truth. Lucas
chose the generator on 2026-11-30: **Pak et al. (2024)'s structure with
sequestration added**. This file is the specification and the open decisions.
Nothing has been run.

## The generator

Pak, Kamiya and Greischar 2024 (Evolution 78:1287), equations 3-5, with
transmission investment c = 0 since only asexual dynamics are needed:

    dR/dt  = lambda (1 - R/K) - p M R - muR R
    dI_1/dt = p M R - (n/alpha) I_1 - muR I_1
    dI_i/dt = (n/alpha) I_{i-1} - (n/alpha) I_i - muR I_i      i = 2..n
    dM/dt  = beta (n/alpha) I_n - p M R - muM M

plus **sequestration, which Pak et al. do not have**: each development
compartment is split into circulating and sequestered, with the
stage-specific hazard from the Kriek (2003) / Archer (2018) sigmoid,
exactly as in `make_log_y_vals` and in Greischar and Childs's own
`RunRBC.m`. The observable is the CIRCULATING sum.

**What this buys over Greischar and Childs's `RunRBC.m`** (which is
structurally our own model; `claude/references.md`, "Candidate generators"):
an explicit merozoite stage with its own mortality and delay, growth that is
resource-limited rather than constant-PMR, and a development-time
distribution we choose rather than inherit. **What it cannot buy:** an
independent sequestration curve. Kriek/Archer is the only published one, so
that component is shared with both our model and theirs, and any claim we
make rests on it being right.

## Parameters

Taken from existing sources where they exist; two were searched for on
2026-11-30 and are flagged.

| symbol | meaning | value | source |
|---|---|---|---|
| `R*` = R(0) | RBC density | 5.0e6 per uL | textbook human value; **no paper cited yet** |
| `muR` | RBC mortality | 1/120 per day | 120 d human RBC lifespan; **textbook** |
| -- | implied baseline production `muR R*` | 41,667 per uL per day | derived; matches the textbook ~2e11 cells/day over 5 L (40,000) |
| `lambda` | maximum RBC replenishment | 8 x baseline = 333,333 per uL per day | **searched**: erythropoiesis rises 4-8x baseline in haemorrhage and haemolysis, up to ~10x under maximal stress. INERT here, see below |
| `K` | replenishment carrying capacity | 5.714e6 per uL | solved from homeostasis, `lambda (1 - R*/K) = muR R*`; the identity reproduces Pak's chabaudi numbers exactly (212,500 both sides) |
| `alpha` | intraerythrocytic development time | the simulation TRUTH | our converged fits give 39.97-41.82 h; Wockner's sine-wave 38.8 h |
| `n` | development-chain shape | >= 384 | this project's settled floor; Park et al. 2020's single-cell figure is 450-1009 |
| `beta` | burst size | 16 | Greischar and Childs's "plausible median from in vitro assays"; plaque assays give 16-20 |
| `muM` | merozoite mortality | 124.8 per day | an 8 min half-life at 37 C, quoted in Pak et al. 2024 from Boyle et al. 2010 and Kumar et al. 2017 |
| `p` | invasion rate | CALIBRATED, not looked up | **searched, no falciparum estimate found**. Pak's chabaudi value, 4.0e-6 from Greischar et al. 2014, gives PMR 2.18 at human RBC density -- far below these data. `p` and `beta` are confounded in the realised PMR, so `p` is solved from the target PMR instead |
| `c` | transmission investment | 0 | asexual dynamics only |

Realised per-cycle multiplication, at abundant RBC:

    PMR = beta * [p R / (p R + muM)] * exp(-muR * alpha)

so `p = muM/R* * f/(1-f)` for an invasion fraction `f = PMR / (beta e^{-muR alpha})`.
PMR 5 needs `p` = 1.16e-5, PMR 10 needs 4.32e-5 (per uL per merozoite per day).

## Two consequences that the arithmetic forces

**1. Resource limitation cannot bite at IBSM densities, so it is not where
the independence comes from.** The highest parasitaemia in the data is 1.1e5
per mL = 110 per uL, which is 2.2e-5 of the RBC pool; cumulative RBC
consumption over the whole observed infection at PMR 10 is ~122 per uL,
2.4e-5 of the pool, against replenishment of 41,667 per uL per day. The
depletion term is numerically inert. Keep it in for honesty -- it is part of
the structure, and it matters if we ever simulate to higher densities -- but
the generator's independence from our model rests on the MEROZOITE STAGE and
the DEVELOPMENT-TIME DISTRIBUTION, not on resource limitation.

**2. A burst size of 16 caps the true PMR at about 15.8, below what the
standard methods report from these data.** With `beta` = 16 and the 8 min
merozoite half-life, PMR 16 needs an invasion fraction of 1.01 and PMR 30
needs 1.90: both impossible. Meanwhile Wockner's log-linear PMR48 has a
median of about 30 across subjects and Greischar and Childs's PMRobs about
52. So **the generator cannot produce a truth as large as the published
estimates** -- which is Greischar and Childs's entire thesis, now forced on
us by the parameterisation. The recovery test therefore has to be run at a
true PMR well below the published numbers, and the question becomes how far
each method overshoots.

## Open decisions, for Lucas

1. **Which true PMR values.** Greischar and Childs use 6 throughout. A range
   (say 4, 6, 10, 14) shows how recovery degrades and avoids resting the
   result on one choice.
2. **Which true cycle lengths.** At least one at our estimate (~40 h) and one
   at the classical 48 h, since PMR48's bias depends entirely on that gap.
3. **The initial age distribution**, which is the unresolved inoculum
   question. The recovery test waits on it (Lucas, 2026-11-30).
4. **Whether to source R(0), `muR` and `beta` to papers** rather than
   textbook values and an indirect citation.
