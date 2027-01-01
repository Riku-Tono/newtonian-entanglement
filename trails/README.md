# Quantum Entanglement Trail Map

[日本語](README_ja.md) · [Manuscript index](../multiscale/README.md) · [Three-body synthesis](../ja/multiscale/three-way.md)

**Two cats place wave packets at exactly the same positions and momenta, with the same weights. Only the phases differ. Will the cats measure the same entanglement later?**

![Three paths explore attainable values, typical behavior and prediction. They meet at a golden observatory. A side trail leads to a black hole.](images/overview-en.png)

The **coefficient c** is the limit of the entanglement entropy S divided by L = log₂(1/h) as the dimensionless Planck constant h tends to zero. The observation time stays fixed while h decreases.

[Part 1](../multiscale/law.md) asks how much position and momentum data reveal. In [Part 2, §8](../multiscale/phase.md), two initially unentangled particles attract each other under Newtonian gravity. Pick any positive observation time first. **On one specially chosen layout, phases alone can tune c to any value from 0 to 1.** Three trails start here.

These notes describe the research drafts as of 2 January 2027, which await expert review. Follow the links for the assumptions and arguments. The later papers include Japanese appendices.

## Blue trail · What can change?

![A clock tower, two cats stretching a spring and three islands mark changes in observation time, force and particle count.](images/blue-en.png)

- **Clock tower**　For two particles coupled by a spring, choose any countable set of nonzero times in advance. One preparation can give c = 0 at all of them. Yet with the information curves of Part 2, the lower limit of S/n along h = 2⁻ⁿ is at least 13/36 at almost every time. Even all rational times together have measure zero. [Part 4, §1](../ja/multiscale/harmonic.md) · [Addendum 4, §8](../ja/multiscale/harmonic-return.md)
- **Spring experiment**　Try changing the directions in which the spring acts. With standard Gaussian classical limits and the information curves of Part 2, the largest possible coefficient after one period is 1/3 for coupling along one axis and 1 for all three axes. [Part 5, §14](../ja/multiscale/universality.md)
- **Three islands**　Take three equal masses and compare each particle with the other two. With the same standard Gaussian limits and information curves, the triple (1, 1, 0) is attainable. Even the third entropy diverges, although dividing it by L gives a quantity tending to zero. [Part 6, Addendum 2, §§7–8](../ja/multiscale/gaussian-swap.md) · [Addendum 3, §1](../ja/multiscale/gaussian-divergence.md)

## Green trail · What's typical?

![Ripples by a watermill, cats rolling dice and two arrangements of pebbles illustrate phase errors, random phases and packet displacements.](images/green-en.png)

- **Watermill**　Start with a design for c = 0. Add independent, centered Gaussian phase errors with standard deviation 1/(2√L) radians to the packets. The errors vanish and the coefficient stays zero, yet the entropy gain approaches half a bit. [Part 3, §1](../multiscale/noise.md)
- **Dice clearing**　On the Part 2 lattice, draw each phase independently and uniformly on the circle. Then S/L converges in probability to 1. A coefficient near zero can be engineered, but drawing one by chance is rare. [Part 7, §§3–5](../ja/multiscale/typicality.md)
- **Pebbles by the bridge**　Before drawing the phases, move the centers by up to h<sup>0.4</sup> in six-dimensional position and momentum space. The smallest attainable probability limit is 0.4. Independent displacements uniform in that ball give 1. [Part 7, Addendum, §1](../ja/multiscale/typicality-centers.md)

## Red trail · What should we record?

![A notebook, telescope, close encounter and lighthouse mark four stops on the way to the limits of prediction.](images/red-en.png)

- **Field notes**　Average phase correlations separately for each particle at every lag in the packet labels. In one example, identical autocorrelations at all lags still allow every c from 0 to 1. [Part 8, §6](../ja/multiscale/information.md)
- **Telescope**　For a regular classical limit, keep both endpoints and record coherence at the specified precision for distances above h<sup>0.45</sup> and at most 1/L. The largest possible gap between coefficients with the same record is 0.30. [Part 9, §§3–4](../ja/multiscale/universal.md)
- **Close encounter**　Different tiny tangential velocities can yield coefficients from 0 to 1/2 for states concentrating at the same collision point. Whether 1/2 is the upper limit over all such states remains open. [Part 10, §3](../ja/multiscale/kepler.md)
- **Lighthouse archive**　A fixed number of continuous real statistics recorded separately for each particle can fail to distinguish 0 from 1. The result leaves open different possibilities for unrestricted nonlinear joint records tailored to one observation time. [Part 11, §§4 and 8](../ja/multiscale/obstruction.md)

## Golden observatory and island detour

**At the observatory**　All three questions meet on one three-body layout. Designed phases can give (1, 1, 0). Independent uniform phases concentrate near (1, 1, 1). Yet the two outcomes can have identical phase autocorrelations at every lag. [Synthesis, §§5, 8 and 10](../ja/multiscale/three-way.md) · [PDF](../ja/output/pdf/three-way.pdf)

**On the island**　In a model of black hole information recovery, is the best output for recovering a quantum state also the best one for predicting c? The map uses the research log labels “Folder 6” for the synthesis and “Folder 7” for this application. [Five notes on information recovery](../island/README.md) compare a single use with repeated uses and ask when the measurement can depend on earlier results.

**Inside the observatory**　The new [purity estimate](../review/three-way-purity.md) lets two partners choose their inputs after the draw. The [exchange lemma](../review/three-way-nonresonance.md) deals with asymmetric designs and resonances. See the [guide to the arguments](../review/README.md) for the role of each assumption.

**Two new stops**　Compare [eleven fixed copies with nine adaptive copies](../island/HP-Next/HP-Next.en.md) to see when bounds settle a ranking. At the observatory, read about [the logarithmic factor and shared parents](../review/three-way-revisions.md).
