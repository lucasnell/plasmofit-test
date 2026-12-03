## Every source document in `./pdfs`, and what it is

Source PDFs and their supplements live in `./pdfs`, which is **gitignored**
(`*.pdf`, plus `pdfs/` so the one spreadsheet goes too). Publishers name
these files after their own internal IDs, which carry no information, so
this table is the key. It is also what keeps these notes self-contained:
the files are not in anyone's clone, and the DOI is.

Moved there 2026-12-03 from the repository root and from
`_data/kriek-archer/` and `_data/param-papers/`.

| file | what it is | DOI |
|---|---|---|
| `Archer-2018.pdf` | Archer et al. (2018), "Resistance to *Plasmodium falciparum* in sickle cell trait erythrocytes is driven by oxygen-dependent growth inhibition", *PNAS* | [10.1073/pnas.1804388115](https://doi.org/10.1073/pnas.1804388115) |
| `archer-appendix.pdf` | its supplementary appendix | same DOI |
| `aqy116_suppl_supplement_material.xlsx` | supplementary tables for `Fulgoni-2019.pdf`. Five sheets: notes, then actual and piecewise-regression values for children and adults by age band and sex, for RBC count, haemoglobin, haematocrit, MCV, MCH, MCHC and RDW | [10.1093/ajcp/aqy116](https://doi.org/10.1093/ajcp/aqy116) |
| `boyle-et-al-2010.pdf` | Boyle et al. (2010), "Isolation of viable *Plasmodium falciparum* merozoites to define erythrocyte invasion events", *PNAS* | [10.1073/pnas.1009198107](https://doi.org/10.1073/pnas.1009198107) |
| `Franco-2012.pdf` | Franco (2012), "Measurement of red cell lifespan and aging" | [10.1159/000342232](https://doi.org/10.1159/000342232) |
| `Franco-2013.pdf` | Franco et al. (2013), "Changes in the properties of normal human red blood cells during in vivo aging", *Am J Hematol* | [10.1002/ajh.23344](https://doi.org/10.1002/ajh.23344) |
| `Garg-2015.pdf` | Garg, Agarwal, Dabral, Kumar, Sehrawat & Singh (2015), "Visualization and quantification of *Plasmodium falciparum* intraerythrocytic merozoites", *Syst Synth Biol* 9(S1):S23-S26. **3D7**, in vitro, 100 schizonts counted by each method | [10.1007/s11693-015-9167-9](https://doi.org/10.1007/s11693-015-9167-9) |
| `Fulgoni-2019.pdf` | Fulgoni, Agarwal, Kellogg & Lieberman (2018), "Establishing pediatric and adult RBC reference intervals with NHANES data using piecewise regression", *Am J Clin Pathol* 151(2):128-142 | [10.1093/ajcp/aqy116](https://doi.org/10.1093/ajcp/aqy116) |
| `Hillman-1969.pdf` | Hillman (1969), "Characteristics of marrow production and reticulocyte maturation in normal man in response to anemia", *J Clin Invest* 48(3):443-453 | [10.1172/JCI106001](https://doi.org/10.1172/JCI106001) |
| `Kriek-2003.pdf` | Kriek et al. (2003), "Characterization of the pathway for transport of the cytoadherence-mediating protein PfEMP1 to the host cell surface", *Mol Microbiol* | [10.1046/j.1365-2958.2003.03784.x](https://doi.org/10.1046/j.1365-2958.2003.03784.x) |
| `Kumar-2017.pdf` | Kumar et al. (2017), "Profiling invasive *Plasmodium falciparum* merozoites using an integrated omics approach", *Sci Rep* | [10.1038/s41598-017-17505-9](https://doi.org/10.1038/s41598-017-17505-9) |
| `llinas-2006.pdf` | Llinas, Bozdech, Wong, Adai & DeRisi (2006), "Comparative whole genome transcriptome analysis of three *Plasmodium falciparum* strains", *Nucleic Acids Research* 34:1166-1173 | [10.1093/nar/gkj517](https://doi.org/10.1093/nar/gkj517) |
| `mmcm.pdf` | Greischar & Childs (2023), "Extraordinary parasite multiplication rates in human malaria infections", *Trends in Parasitology* 39(8):626-637. The article, despite the filename | [10.1016/j.pt.2023.05.006](https://doi.org/10.1016/j.pt.2023.05.006) |
| `mmc1.pdf` | its supplement, Box S1 and Figures S1-S8. Elsevier "multimedia component" naming | same DOI; code at [github.com/greischarlab/extraordinaryPMRs](https://github.com/greischarlab/extraordinaryPMRs) |
| `Pak-2024.pdf` | Pak, Kamiya & Greischar (2024), "Proliferation in malaria parasites: how resource limitation can prevent evolution of greater virulence", *Evolution* 78(7):1287-1301 | [10.1093/evolut/qpae057](https://doi.org/10.1093/evolut/qpae057) |
| `Park-2020.pdf` | Park, Huang, Walzer, You, Chi & Buchler, "Heterogeneous timing of asexual cycles in *Plasmodium falciparum* quantified by extended time-lapse microscopy". **bioRxiv PREPRINT**, posted 2018-06-12, this version 2020-04-24 | [10.1101/344812](https://doi.org/10.1101/344812); data [10.5061/dryad.7sqv9s4q0](https://doi.org/10.5061/dryad.7sqv9s4q0) |
| `Reilly-2007.pdf` | Reilly, Wang, Steuter, Marx & Ferdig (2007), "Quantitative dissection of clone-specific growth rates in cultured malaria parasites", *Int J Parasitol* 37(13):1599-1607 | [10.1016/j.ijpara.2007.05.003](https://doi.org/10.1016/j.ijpara.2007.05.003) |
| `Wu-2015.pdf` | Wu et al. (2015), "Complete blood count reference intervals for healthy Han Chinese adults", *PLoS ONE* | [10.1371/journal.pone.0119669](https://doi.org/10.1371/journal.pone.0119669) |

Ten macOS AppleDouble files (`._*.pdf`, 163-881 bytes each) came across with
the papers and are junk; `rm pdfs/._*` clears them.

**`Park-2020.pdf` has no peer-reviewed version.** OpenAlex and a web search
on 2026-12-03 found only the bioRxiv preprint, cited twice, with no journal
version linked. This matters: **the `n_c` = 768 choice for entries 75-76
rests on its Table 1**, whose two synchronized replicates give per-cycle CVs
of 3.15% and 4.71% and so imply `n_c` of 1009 and 450. It is the only
measurement of that quantity we have and it has not been refereed. Report
the `n_c` pin as conditional on it.

## Greischar & Childs (2023), "Extraordinary parasite multiplication rates in
## human malaria infections", Trends in Parasitology 39(8),
## doi 10.1016/j.pt.2023.05.006

`mmcm.pdf` (article) and `mmc1.pdf` (supplement) in the repo root, untracked.
Argues that established methods return implausibly large parasite
multiplication rates, and that the inflation comes from two things: some
developmental ages are easier to sample than others, and **the distribution
of developmental ages changes over the course of infection**.

**Directly relevant to thread 5.** That second mechanism is the
desynchronisation this project found `n_c` controls, and the first is a
sampling-vs-stage-structure interaction the model represents only through
`b_shape` and the Erlang chain. Read before writing up the `n_c` result:
it is prior art on the same confound, from the same department, and the
`n_c = 96` rung losing 71.8 elpd is an instance of exactly the problem it
describes. The supplement lists code and malariatherapy data at
https://github.com/greischarlab/extraordinaryPMRs (322 patients).


## Smith et al. (2020), "An intrinsic oscillator drives the blood stage cycle
## of the malaria parasite, Plasmodium falciparum", Science 368(6492), 754-759,
## doi 10.1126/science.aba4357

PDF and supplement read 2026-11-02 (`_data/new-info/`, gitignored). Fits a
phase-oscillator model to population staging data for four *P. falciparum*
strains plus HB3. **Table S6, CoV of the cycle period at each strain's best
mean period: 3D7 2.76% (39 h), SA250 10.2% (54 h), FVO 8.17% (43 h), D6
0.227% (36 h), HB3 8.27% (46 h)**; fibroblast circadian reference 8.45%. For
3D7 at +/- 1 h on the mean period, 3.65% (38 h) and 4.20% (40 h). **3D7 has
the largest model error of the five** (1.16-1.59 against 0.168-0.647), so it
is the strain their model fits worst.

**It is NOT an anchor for `n_c`, and this matters.** Their supplement states
they "do not explicitly model cycle-over-cycle variability or within-cycle
variability of an individual parasite's cycle length ... and instead assume
each parasite has a constant natural IEC frequency", their data being under
two cycles long. So their CoV is PERSISTENT between-parasite heterogeneity,
whose population spread grows LINEARLY in cycles. The Erlang chain's
CV = 1 / sqrt(`n_c`) is the per-cycle, within-lineage kind, whose spread
grows as sqrt(cycles). Reading 2.76% as 1 / sqrt(`n_c`) would give `n_c`
1313; that reading is wrong. See `_scripts/unitsim-external-anchors.R` and
`findings.md`, "What the literature can and cannot anchor".

## Park, Huang, Walzer, You, Chi & Buchler (2020), "Heterogeneous timing of
## asexual cycles in Plasmodium falciparum quantified by extended time-lapse
## microscopy", bioRxiv 10.1101/344812; data at doi 10.5061/dryad.7sqv9s4q0

PDF read 2026-11-02 (`_data/new-info/`). **The one source that separates the
two kinds of variability, by direct single-cell time-lapse of 3D7HT-GFP**,
the trials' 3D7 background. It times each founder's burst and each of its
progeny's next burst, so the burst-to-burst interval is one parasite's cycle,
and decomposes it as tau_ik = tau_i + tau_k: **sigma_i = founder variance
(between lineages, persistent) and sigma_k = sibling variance (within one
founder's progeny, per cycle)**. Table 1: synchronized rep 1 tau 54.0 h,
sigma_i 2.9, sigma_k 1.7; unsynchronized rep 1 tau 57.5, sigma_i 4.9,
sigma_k 5.0; synchronized rep 2 tau 57.3, sigma_i 2.7, sigma_k 2.7.

**sigma_k is the quantity `n_c` represents**, giving `n_c` 1009 and 450 in
the two synchronized replicates and **132 in the unsynchronized one**.
**sigma_i is a mechanism the model has no term for** and is as large as
sigma_k.

**Why the synchronized replicates are the right analogue** (Lucas,
2026-11-09, and it is Park's own explanation). Their Discussion: "artificial
synchronization reduced both sibling and founder variation in the asexual
cycle period by two-fold (Table 1). The mechanism for this variance
reduction is unknown, but **selection for ring-stage parasites** could
reduce asexual cycle variability by affecting cell physiology and/or the
population demographics". The Wockner inoculum is ring-selected twice over
-- venous blood holds only circulating iRBCs, and only rings survive
Glycerolyte freezing -- so it went through the step Park names.

**This ground is chosen because it is NOT circular**, and that is the whole
point of an external anchor. The tempting alternative, "IBSM infections
have a high sine-wave amplitude so they are synchronous so use the
synchronized replicates", uses the data's own synchrony to pick the anchor
that is meant to constrain synchrony. Ring selection is a fact about how the
inoculum was prepared, known independently of any fit.

Caveats, in order of how much they could matter:
1. **The two-fold difference is the finding; ring selection is Park's
   speculation about it**, offered in discussion and not tested.
2. **It may not persist, and NO AVAILABLE DATA CAN SETTLE THAT** (checked
   2026-11-09). Park's imaging "was limited to 80+ hours because uninfected
   red blood cells started lysing", against a ~55 h cycle, so each lineage
   is followed for ONE burst-to-burst interval: founder's first burst to its
   progeny's second burst, and no third burst. Their Dataset S1 (Dryad
   doi 10.5061/dryad.7sqv9s4q0) holds exactly those three columns, so
   downloading it would not help; "quantification of variability in the
   timing of bursts over one asexual cycle" is their own description. A
   within-dataset decay test is not available either: in the synchronized
   culture all founders burst within ~10 h of release (mean 6.8, sd 4.1),
   so time since ring selection barely varies. Smith et al.'s data are
   under two cycles likewise. These observations run 72-216 h, cycles 1.6
   to 4.8 after injection, so if the reduction is transient the rate would
   rise over the infection and `n_c`, one constant for the whole
   trajectory, would average over it, weighted toward the later cycles
   where the data are. The decay-law test (2026-10-08, SLURM 29684) is the
   closest the real data come, and it could not distinguish sqrt(cycles)
   from a linear component, so they lack the power to detect it either.
   **Treat this as a standing limitation, not an open task.**
3. In vitro; mean periods 54-57 h under the microscope against ~39-43 h
   expected, which they attribute to culture conditions, having ruled out
   GFP burden and photo-toxicity (Fig. S4, control 48.7 +/- 5.0 h). CV is
   scale-free, but culture stress could inflate it.
4. Three replicates, no interval on sigma_k.

## Greischar, Savill, Reece & Mideo (2024), "How to quantify developmental
## synchrony in malaria parasites", Frontiers in Malaria,
## doi 10.3389/fmala.2024.1386266

Found 2026-11-02. Fits a Leslie matrix to iRBC time series sampled several
times per cycle, with a **symmetric Beta initial age distribution and a
shape parameter** — the same device as this project's `b_shape` — and
defines synchrony as one minus the fraction of a cycle over which 99% of
iRBCs burst. **Relevant limitations they report, which match ours**:
initial synchrony and its decay are not separated (synchrony is assumed
constant); with even sampling twice per cycle, median age and bursting
duration trade off and are not identifiable; validation is on simulated
data only, because the stage-percentage method is biased and there is no
empirical benchmark. Also cites Greischar et al. (2019), Trends Parasitol.
35, 341-355, "The challenge of quantifying synchrony in malaria parasites".


## Wöckner et al. (2020), J Infect Dis 221:963-972 — the source data

PDF and supplements read 2026-11-02 (`_data/new-info/Wockner-2020/`). Useful
facts for anchoring, found while looking for one on `sd_iRBC`:
- **No replicate spread is available.** Samples were run in duplicate or
  triplicate in a single assay and **geometrically averaged on the log10
  scale** before release; Supplementary Table 2 (the released data, with
  `log10.av.ppml` and the same `Trial:CHn:Snnn` keys as
  `_data/wockner-cleaned.csv`) holds only the averages. The qPCR technical
  error that would anchor `sd_iRBC` is therefore not in the published data.
  Limit of detection 64 parasites/mL.
- Their sine-wave fit gives a parasite life cycle of **38.8 h (95% CI
  38.3-39.2)** overall, and by subject mean 39.5 h with sd 4.04 over 128
  subjects, range 30.6-55.0 (Supplementary Table 5). That sd is **between
  hosts**, not between parasites, so it anchors neither `n_c` nor `b_shape`.
- All inocula are 3D7 from the QIMR-B master cell bank; "the inoculum was not
  synchronized between cohorts", which is about phase, not spread.


## The QIMR-B 3D7 inoculum: McCarthy et al. (2011), PLoS One 6:e21914;
## Cheng et al. (1997), Am J Trop Med Hyg 57:495-500

Traced 2026-11-09 from Wöckner et al. (refs 9 and 37; their Discussion says
all IBSM inocula "were prepared from a single donor unit collected from a
volunteer experimentally infected by mosquito bite from a single P falciparum
3D7 in vitro culture"). McCarthy et al. 2011 (Methods, read via PMC
PMC3159571): mosquitoes fed on 3D7 gametocytes bit a healthy volunteer; **a
500 mL unit of blood was taken 13 days after the bites, six hours after he
became ill with high fever**; leucocyte-depleted, mixed with **Glycerolyte
57**, frozen in 1 mL vials in liquid nitrogen. Inocula: an aliquot thawed,
washed, diluted; **thaw to injection <= 60 min**, on ice; "~30% of blood
stage parasites were viable". Donor parasitaemia and stage composition are
NOT reported there; they are in Cheng et al. 1997, below.

**Cheng et al. 1997, read 2026-11-09** (PDF from Lucas, `_data/malaria-inoc-x/`,
gitignored; scanned, read as page images). Two donors, bitten on day 0 and
again on day 2 by sporozoite-positive mosquitoes; parasites first
PCR-detectable on day 5.5 (volunteer 2) and 6.5 (volunteer 1). 500 mL was
taken from each "6 hr after they became ill and developed high fever (13 and
14 days after the initial mosquito bites, respectively)"; the Results date
the two collections to days 12.5 and 13.5. **Parasitaemia at collection, by
microscopy: 18 per uL (volunteer 1) and 290 per uL (volunteer 2)**; the
stored blood from volunteer 2 held 400 infected cells per uL of packed
cells. Leucocyte-filtered, Glycerolyte 57, 1 mL aliquots; thawed into 12%
then 1.6% saline, washed, injected. **Stage composition is not reported.**
Their own growth model assumed "the inoculum had two broods of parasites
separated by 24 hr and that parasites older than 24 hr would be
sequestered", under a 48 h cycle, and estimated **39% of the parasites
dividing in the first 24 hr**.

## Woolley et al. (2021), "Development and evaluation of a new Plasmodium
## falciparum 3D7 blood stage malaria cell bank for use in malaria volunteer
## infection studies", Malar J 20:93, doi 10.1186/s12936-021-03627-z

Read 2026-11-09 (PDF from Lucas). Confirms that the bank behind every study
in `_data/wockner-cleaned.csv`, **3D7-V2, was produced in 1995 from Cheng et
al.'s two volunteers**, 500 mL each "six hours following the onset of fever",
and that 3D7-V2 was chosen over 3D7-V1 for its higher parasitaemia (0.1%
against under 0.01% of erythrocytes). Two numbers bear on the inoculum's
ages:
- **Inocula are dosed on RING-STAGE parasites.** The dilution targets "the
  number of viable ring-stage parasites in each 2 ml inoculum, taking into
  account ... the percentage of parasitized erythrocytes, the percentage of
  ring-stage erythrocytes, and parasite viability", and the percentage of
  ring-stage parasites is measured by film microscopy for each bank.
- **Their new bioreactor bank was 96% ring-stage.** That is a cultured,
  deliberately staged bank, not the 1995 donor blood, so it is an analogue
  rather than a measurement of 3D7-V2; the ring percentage of 3D7-V2 itself
  is not given in either paper.

Two consequences for the model (`findings.md`, "The inoculum's ages"): the
injected iRBCs are the donor's CIRCULATING iRBCs, and only rings survive
Glycerolyte freezing (ATCC product sheet 50110, read 2026-11-09: "Only young
cells (rings) can be frozen in glycerolyte medium ... because their
membranes are more robust"); and every unit received the SAME donor
material, so all 14 units share one t = 0 age distribution.

## Cao et al. (2019), "Modeling the dynamics of Plasmodium falciparum
## gametocytes in humans during malaria infection", eLife 8:e49058

Read 2026-11-09, PDF confirming the web read. Within-host model fitted to 17
volunteers given ~2800 3D7 iRBCs (Collins et al. 2018). The inoculum's ages
are **Gaussian with mean mu and sd sigma, estimated per volunteer with flat
priors U(0, 35) h and U(0, 20) h**, no biological justification given;
cycle fixed at 42 h, sequestration age fixed at 25 h. Posteriors only in
figure supplements. Prior art for the same free initial age distribution
this project uses, equally unconstrained.


## Garg et al. (2015), "Visualization and quantification of Plasmodium
## falciparum intraerythrocytic merozoites", Syst Synth Biol 9:S23-S26,
## doi 10.1007/s11693-015-9167-9

Sent by Lucas 2026-12-03. **The strain is 3D7**, the one in these data, in
vitro, sorbitol-synchronised. A methods paper: the same 100 schizonts were
counted by classical 2-D light microscopy and by 3-D volumetric confocal
reconstruction with Imaris.

| method | mean merozoites per schizont |
|---|---|
| 2-D, one optical plane | **15** |
| 3-D, whole schizont volume | **22** |

"although few schizonts had more than 30". Their introduction gives the
genus-wide range as **8 to 36**.

**Why this matters more than another burst-size number.** It is a
measurement of the BIAS in every 2-D count, not an alternative count. Reilly
et al. (2007) -- our burst-size source, and cited by Garg -- counted
"using light microscopy (1000x)" on Giemsa-stained smears, selecting
schizonts with "clearly separated merozoites with limited overlaps", which
is exactly the 2-D procedure Garg says misses merozoites outside the focal
plane. Garg's own 2-D figure of 15 sits inside Reilly's range (Dd2 17.52,
HB3 14.83), so the 3-D/2-D ratio of **1.47** plausibly applies to them:
Dd2 would be ~25.7 and HB3 ~21.8.

**Caveats.** One strain, one lab, 100 schizonts, a four-page supplement
article; no uncertainty is given on either mean; and in vitro burst size is
not in vivo burst size. It should raise the burst size we use and widen the
uncertainty on it, not replace one point estimate with another.

## Reilly, Wang, Steuter, Marx & Ferdig (2007), "Quantitative dissection of
## clone-specific growth rates in cultured malaria parasites",
## Int J Parasitol 37:1599-1607, doi 10.1016/j.ijpara.2007.05.003

In vitro growth rates of cultured P. falciparum clones, measured by flow
cytometry over several cycles. Relevant here as an in-vitro comparator for
`R`, the burst size, and as another instance of the pattern recorded under
"In vitro cycle lengths are LONGER than every in vivo estimate here". NOT
read in detail yet; listed so the file in the repository root is identified.

## Fulgoni, Agarwal, Kellogg & Lieberman (2018), "Establishing pediatric and
## adult RBC reference intervals with NHANES data using piecewise
## regression", Am J Clin Pathol 151:128-142, doi 10.1093/ajcp/aqy116

Age- and sex-specific reference intervals for red cell indices from NHANES
1999-2012, n = 44,328, by piecewise regression. The supplementary workbook
in the repository root holds the tables. Bears on the model only through
`blood_volume_ml`, the 5000 mL that `archer_stan_data(inoc_size = )` uses to
turn an inoculum count into a concentration, and on any conversion between
parasites per microlitre and parasites per host. **That anchor is not in
use**: every production fit here has `total0_anchor = 0` and relies on the
widened `log10_total0` prior instead (settled 2026-09-24). NOT read in
detail; listed so the file is identified.

## Llinas, Bozdech, Wong, Adai & DeRisi (2006), "Comparative whole genome
## transcriptome analysis of three Plasmodium falciparum strains",
## Nucleic Acids Research 34:1166-1173

PDF from Lucas 2026-11-09 (repo root, gitignored). Hourly sampling of a
highly synchronized culture through the IDC for **3D7**, Dd2 and HB3 (time
courses 53, 50 and 48 h). **Figure 1 carries the morphological staging** --
percent ring, trophozoite and schizont -- as a grey band above each
phaseogram. There is no table for it, so the numbers in
`_data/ring-stage-window-2026-11-09.txt` are READ OFF THE FIGURE by pixel
classification (`_scripts/ring-stage-window.R`) and are approximate.

For 3D7, taking the IDC as the span to the reappearance of rings: ring
percent peaks at 96%, falls below 50% at **0.295 of the cycle**, crosses the
trophozoite curve at 0.299, and is gone by 0.326. **At a 48 h cycle that is
rings to about 14-16 h.** This is an independent check on Smith et al.'s
fitted 0.312 for 3D7, which it matches to within ~1 h, and the two come from
different cultures, different laboratories and different methods (fitted
transition phase against raw staging).

Note the IDC here is ~49 h by the same reading, against Smith's 39 h for
3D7 and the 38.8-41.2 h these data give, so the FRACTION is the transferable
quantity, not the hours.

## Is there a post-inoculation developmental delay? Literature search, 2026-11-20

Lucas asked for evidence that blood-stage parasites pause after experimental
(or vector) inoculation, to judge entry 59's per-unit delay (fitted 2.6-11.6
h, posterior means; `findings.md`, "Entries 58 and 59"). Own library first
(`_data/malaria-inoc-x/malaria-inoc/`, `mmc1.pdf`, `mmcm.pdf`,
`llinas-2006.pdf`), then web and Consensus searches. Most entries below are
read from ABSTRACTS or search summaries only, marked so.

**No direct evidence found** of a pause of hours in blood-stage development
after IBSM inoculation or after natural infection. IBSM growth analyses
anchor the intercept at the inoculum and model growth from there; none I
found includes a delay term.

What bears on it:
- **Handling of the inoculum (own library, McCarthy et al. 2011, full
  text):** thaw to injection <= 60 min, syringes kept on ice. Development
  stops in the cold, so this is a pause, but of at most about an hour.
- **Short temperature excursions do not matter; long ones slow development
  (Singhaboot et al. 2019, AJTMH, abstract):** 2 h at 32-40 C did not change
  the multiplication rate; 48 h at 32-34 C or 40 C cut it (9.1 at 37 C
  against 2.3-2.4 and 0.4) and delayed development.
- **Cold arrest is reversible and used for synchronisation** (search
  summary of a Thai method paper, 8-24 h at low temperature; not read).
- **Rings can enter reversible arrest under stress, but no inoculation
  trigger is documented:** artemisinin-induced ring dormancy lasting days
  (several papers, abstracts; Nature Communications 2024 on a ~5-day
  maturation of dormancy); isoleucine starvation slows development
  reversibly, parasites viable 72 h (Babbitt et al. 2012, PNAS, abstract; a
  2020 Malaria Journal follow-up finds slow growth, not true arrest).
- **Freeze-thaw effects on timing are unmeasured:** Thiam et al. 2022
  (Front Cell Infect Microbiol, search summary) measured multiplication per
  48 h over three cycles after thawing clinical isolates and report minimal
  effects on invasion; no developmental timing. Rodent P. berghei from frozen
  donors became patent a day later than from fresh (Apsari et al. 2025,
  abstract), which a smaller viable dose explains as well as a delay.
- **Host rhythms shift timing gradually, by SHORTENING, in rodents
  (O'Donnell, Greischar and Reece 2021, Parasite Immunology,
  doi:10.1111/pim.12898, abstract and summaries):** P. chabaudi mistimed by
  12 h relative to host feeding realigns over 5-7 cycles by speeding up 2-3
  h per cycle. A phase shift spread over cycles, the opposite sign to a
  pause, and not shown for P. falciparum in humans. P. falciparum responds
  to melatonin in culture (Garcia lab; abstracts).
- **Natural (vector) route:** the blood stage starts from liver merozoites;
  in P. chabaudi liver egress is timed to host feeding, after a fixed
  pre-erythrocytic period in clockless hosts (Herbert-Mainero et al. 2026,
  Commun Biol, abstract). Timing is set before the blood stage begins, so it
  does not imply a blood-stage pause.


## Could the thaw-to-injection window age the inoculum past rings? 2026-11-26

Lucas asked this against entry 61's fitted delays (2.7-10.3 h) and entry
63's phases (7.75-38.92 h of a ~40.8 h cycle).

**What the protocol says** (McCarthy et al. 2011, full text in
`_data/malaria-inoc-x/malaria-inoc/McCarthy-2011.pdf`, verbatim): an aliquot
of the seed stock "was thawed, washed, and the inoculum prepared by diluting
to the appropriate dose and volume and dispensed aseptically into 2 mL
syringes"; "Each challenge inoculum was dispensed into syringes and stored in
sealed plastic bags on ice until administered. The time between thawing and
injection was required to be <= 60 minutes." Woolley et al. 2021 describes
the same thaw-wash-dilute preparation for the later bank and gives no
timing. So there IS a window, of at most 1 h, and the inoculum spends most
of it on ice.

**Too small, and the wrong direction.**
- One hour is about 7-8% of the 13 h ring window
  (`findings.md`, "What the literature can and cannot anchor"), so only
  cells already at the very top of it could cross into early trophozoite,
  and only if the whole hour were spent at 37 C.
- It is not. The ATCC Glycerolyte protocol (same directory) thaws at 37 C
  then washes with 5 min and 2 min stands at room temperature, after which
  the syringes are on ice. Development is slow at room temperature and
  arrested in the cold -- cold incubation is used deliberately to
  synchronise cultures -- and Singhaboot et al. 2019 found 2 h at 32-40 C
  did not change the multiplication rate at all.
- The sign is wrong for a DELAY. Ageing during handling makes the parasites
  OLDER at injection, which ADVANCES the oscillation; the model's delay
  RETARDS it. Handling-time ageing is a phase shift of about +1 h.
- It cannot be per-unit. The shift is shared by every unit that followed the
  protocol, and the model's shared start absorbs a common 1 h offset
  entirely. Even if actual times ranged over the whole 20-60 min, the spread
  is ~0.7 h against fitted per-unit offsets of 3-30 h.

**What is genuinely unknown, and is the better candidate.** The STAGE
COMPOSITION of the bank actually used, 3D7-V2, has never been reported.
Cheng et al. 1997 gives parasitaemia but not stages; Woolley et al. 2021's
96% rings is for the new bioreactor bank (3D7-MBE-008), not the 1995
material. "Ring-only" has therefore always been an inference from the
freezing chemistry (ATCC: only rings survive Glycerolyte), never a
measurement of this inoculum. If 3D7-V2 held a real fraction of later
stages that survived freezing, that would supply what entries 58 and 63
want far more plausibly than the handling window does. **Worth asking
QIMR-B for 3D7-V2's ring percentage**, alongside the per-replicate values
already wanted for `sd_iRBC`.

**Not verified:** Wockner et al. pool 13 trials run over many years, and only
the founding protocol description has been read here. Whether every trial
used the same <= 60 min rule, and what the actual times were, is not
reported in anything read so far.


## Candidate generators for the recovery test, 2026-11-30

Lucas sent `Pak-2024.pdf` (Pak, Kamiya and Greischar 2024, Evolution 78:1287,
"Proliferation in malaria parasites: how resource limitation can prevent
evolution of greater virulence") as a possible P. falciparum-parameterised
generator, with their code at github.com/greischarlab/burstsize as a
fallback. Both read 2026-11-30; the two repos are cloned, untouched, into
`_data/ext-burstsize/` and `_data/ext-extraordinaryPMRs/` (gitignored).

**Pak et al. 2024 is parameterised for P. chabaudi, not P. falciparum.** All
17 "falciparum" mentions in the paper are citations or in-vitro asides; the
`burstsize` code has none. Its model: RBCs invaded by merozoites, a fraction
1 - c proliferating as infected RBCs that burst to release beta merozoites
after a delay, intraerythrocytic development as an Erlang chain of shape n,
RBC intrinsic mortality and replenishment, merozoite mortality (life span
~30 min). **It has NO sequestration** -- the word appears only in reference
titles -- which for falciparum is disqualifying as it stands, since
sequestration is what leaves only ~40% of the cycle visible and is the
mechanism we expect to bias a sine-wave fit.

**Greischar and Childs's own PMR simulations ARE human malaria, and the model
is OURS.** `RunRBC.m` in `extraordinaryPMRs`: a two-chain circulating and
sequestered age-structured ODE; the SAME Kriek (2003) via Archer (2018)
sequestration sigmoid, with the constants character-for-character identical
to `make_log_y_vals` (p1 = 11.3869/467.6209, p3 = 18.5802, p4 = 0.2242); a
constant PMR R applied on cycle completion; and an initial age distribution
that is a symmetric Beta over the cycle, circularly shifted -- which is
entry 54's wrapped start with its `b_offset`. The only differences: their
compartment count is tied to 10-minute resolution (288 for a 48 h cycle
against our `n_c` 384), and their starting sequestered split is a hard
cutoff at 50% of the cycle rather than by y(age).

**Consequence for the recovery test.** Simulating from `RunRBC.m` would make
our model essentially correctly specified, so it could demonstrate that the
sine-wave, peak-to-peak and PMR estimators are biased -- Greischar and
Childs's published result -- but could NOT fairly adjudicate our model
against theirs. And no off-the-shelf independent falciparum generator
exists: any falciparum generator needs sequestration, and the Kriek/Archer
curve is the only published one, so that component is shared whatever we do.
Independence has to come from the parts our model ASSUMES: constant PMR (Pak
has resource limitation, so PMR falls as RBCs deplete), no merozoite stage,
Erlang development at a particular `n_c`, and a fixed burst size.


## Where the sequestration curve actually comes from, 2026-11-30

Lucas supplied `Kriek-Archer.tar.gz` (both papers and the Archer supplement,
extracted to `_data/kriek-archer/`) after I flagged that the most
load-bearing assumption in every model here was one we had never read. The
chain, end to end:

1. **Kriek et al. 2003** (Mol Microbiol 50:1215), Figure 2: an **A4** culture
   was tightly synchronised by consecutive sorbitol lysis and Plasmagel
   flotation, and the next generation sampled at intervals and analysed **by
   flow cytometry** for PfEMP1 on the RBC **surface**, reported as relative
   mean fluorescence intensity. Their own summary: exposed PfEMP1 "increases
   rapidly between 16 and 20 h post-invasion, reaches a plateau".
2. **Archer et al. 2018** SI Appendix: "Curve fitting from Fig 2 data from
   Kriek et al (2003). **Data obtained using grabit**" -- i.e. the points
   were digitised off the published figure image -- then fitted in MATLAB
   with `sigm_fit.m` to g(t) = p1 + (p2 - p1)/(1 + 10^((p3-t)p4)), giving
   **p1 = 11.3869** (minimum expression), **p2 = 467.6209** (maximum),
   **p3 = 18.5802** (inflection), **p4 = 0.2242** (steepness).
3. Archer's main text then reads the normalised curve as the sequestered
   fraction: "sequestration of cells was modeled as a sigmoidal function of
   the developmental stage (hpi) fitted from Kriek et al. (34), corresponding
   to approximately 50% of cells sequestered by 18.58 hpi."

**So the curve this project, Greischar and Childs's simulator, and the
planned generator all share is:** a surface-protein fluorescence time course,
for ONE PfEMP1 variant in ONE strain (**A4, not the 3D7 of these data**),
in STATIC culture with no flow and no endothelium, **digitised off a figure**,
fitted with a four-parameter sigmoid, and then **reinterpreted as the
proportion of cells sequestered**. PfEMP1 on the surface is what makes
cytoadherence possible; it is not a measurement of how many cells are
adherent. The six and seven significant figures in p1 to p4 are an artefact
of the curve fit, not precision in the biology.

Our implementation is faithful to Archer's: their
`y = 1 - (p1 + (p2-p1)/(1 + 10^((p3-x)p4)))` with p1, p2 scaled by the
maximum, and our `make_log_y_vals`, both reduce to
y = (1 - p1/p2) u/(1 + u) with u = 10^((p3-x)p4). Checked algebraically
2026-11-30.

**Why this matters more than the other unsourced parameters.** The profile
of the midpoint (`findings.md`, "Profile of the sequestration midpoint")
found that the two ring-only models independently prefer 18-21 h, and I
reported their agreement with the published 18.58 h as a point in favour of
the biology. That agreement is worth less than it looked: 18.58 h is the
inflection of a PfEMP1 expression curve, not a measured sequestration time.

## In vitro cycle lengths are LONGER than every in vivo estimate here

Collected 2026-11-30 while sourcing the generator's parameters:

| source | strain | cycle length |
|---|---|---|
| Park et al. 2020 Table 1, single-cell time-lapse | 3D7HT-GFP | 54.0, 57.5, 57.3 h (three replicates) |
| Reilly et al. 2007 Table 2, culture | Dd2 | 44.1 h (median 43, range 39-48) |
| Reilly et al. 2007 Table 2, culture | HB3 | 49.7 h (median 51, range 42-54) |
| Wockner et al. 2020, sine-wave overall | 3D7 in vivo | 38.8 h (95% CI 38.3-39.2) |
| this project, entries 61 / 63 / 54 | 3D7 in vivo | 39.97 / 40.84 / 41.82 h |

**Every in vitro measurement exceeds every in vivo estimate, and Park's 3D7
is the longest of all at 54-57 h.** Neither in vitro figure is a measurement
of what the in vivo models estimate, and culture conditions are not a host,
so this does not adjudicate anything -- but a 15 h gap between the same
strain in culture and in a volunteer is large enough that it belongs in any
write-up of a cycle-length estimate.
