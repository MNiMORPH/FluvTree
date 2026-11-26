# Enhancement (draft): the threshold of motion on a sloping bed, and delta foresets

Status: **parked idea** (AW, 2026-11-26). Not built. Related: `DESIGN-evolving-channel.md` (the delta front);
`ENHANCEMENT-lakes-and-fine-sediment.md`.

## The idea (AW)

A delta foreset forms by granular collapse at the angle of repose. FluvTree moves sediment only through a Shields
stress, and its critical Shields number is a constant, which amounts to assuming that the slope of the bed is
unimportant. On a steeper bed the weight of a grain stops being only a restoring force and becomes, in part, a
driving force, by an amount that depends on the angle. That does not matter for low-gradient rivers. Included, it
might let one transport rule carry the sediment both along the river and down the delta front, self-consistently.

## What it would be

For a bed that slopes downstream at the angle $\theta$, with angle of repose $\phi$, the standard correction (from
the balance of forces on a grain; written here from memory and to be checked against a source before use) is

$$\tau^*_c(\theta) = \tau^*_{c,0}\,\frac{\sin(\phi - \theta)}{\sin\phi}
= \tau^*_{c,0}\,\cos\theta\left(1 - \frac{\tan\theta}{\tan\phi}\right).$$

It falls to zero at the angle of repose. In a law of the form $q_s \propto (\tau^* - \tau^*_c)^{3/2}$, a bed steeper
than repose then has a negative threshold and a positive transport with no flow at all: the excess above repose is
shed, which is the foreset, from the same rule that moves gravel in the river.

## Why not now

1. **It is below the grid.** A foreset is about twice as long as the water is deep: tens of meters in a lake tens of
   meters deep. Between cells a kilometer or two apart the slope across the delta front is of order 0.01, far from
   repose, so the correction would never act. At this resolution the front is a step one cell long, which is what
   the model gives already.
2. **It needs the bed slope, not the friction slope.** The closures are handed the friction slope. This correction
   depends on the slope of the bed itself, so the closure's interface would have to carry both.
3. **It applies to a threshold law.** The gravel closure has a threshold to correct. The sand closure
   (Engelund and Hansen) has none, and would need a separate gravity-driven term.
4. **It perturbs GRLP.** For a river at a slope of 0.005 the threshold falls by about $S / \tan\phi$, of order one
   percent. That is small, but it would move the model off the exact 7/6 law, so it must be off by default.
5. **A caution from the literature, as recalled and not verified:** on steep *channels* the critical Shields number
   is observed to rise with slope (Lamb et al., 2008, cited in the GRLP geometry analysis through
   $\tau^*_c = 0.15\,S^{0.25}$), an effect of shallow, rough flow that runs opposite to the gravity correction. The
   two would have to be reconciled before either is applied over a wide range of slopes.

## When it would be worth doing

On a fine grid, where the delta front is resolved: laboratory deltas, or a study of the front itself.

It does not bear on the over-steep delta top (`DESIGN-evolving-channel.md`, hole 8): that is flow spread thin over a
gentle surface, at slopes where this correction is negligible.
