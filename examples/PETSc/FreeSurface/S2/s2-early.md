# The pressure step can supply unearned kinetic energy

On the first rigid translation step even initially still water gains .002062 in excess of wall work in units of ρR³U². The same number occurs with film disabled, and before either the donor or midpoint momentum update. The pressure calculation constrains a cut, fraction-weighted flux and applies a full-area pressure impulse. **Those two maps are not power adjoints.** The translating frame contribution alone suffices on this step. The oscillating rigid sphere exhibits both frame and laboratory velocity defects. The result requires neither deformation nor a change of water mass across the kick.

Let P denote pressure impulse, G P the actual nodal velocity load from full oriented faces, T P the total impulse on water from the wall, M the old diagonal water mass and b the centre velocity decrement. Use the actual swept volumes in the carrier. With A the pressure graph, d the original rhs and H b its recoil correction, define Q to be the original face flux including recoil and excluding the pressure jump. W is the material velocity relative to translation. Denote the wall trace load by TᵢP. The exact measured pressure loss is

    D = TP·(V*−b/2) + Σ TᵢP·Wᵢ − GP·u − |GP|²_{M⁻¹}/2
      = P·AP − |GP|²_{M⁻¹}/2 + TP·b/2 + P·(d−Hb−AP)
        + P·(Dold−m)/dt + carrier + frame + geometry.

Dold denotes old capacity. Split Q into a limited donor fraction times the interpolated fluid face velocity, the grid sweep with the same factor and the remainder (frame including clipping, limiting and recoil). Carrier is the sum of pressure jumps times the fluid part less GP·u. Frame is the corresponding remainder plus TP·(V*−b). Geometry combines the grid part, capacity change and material work. These are signed differences at a fixed state. Film and advection can affect the next state.

On the rigid oscillation with pressure alone, the wall gave .109582 and the water received .509125. The graph contributed +.543729, the mass norm −.083027, room +.002532, complementarity +.000761, carrier −.174546 and frame −.688992. Total loss was −.399543 with 37 gaining steps of 100. At t=.81 wall and water work were .000701 and .051599. Changing to donor momentum gave total loss −.60176. The spheroid with fixed centre and pressure alone had a minimum step loss −.000523. Separate slip film projection agreed with the positive mass norm on the prescribed tests. See [the controls](s2-A1.csv). The unit is 1.7984728 J.

Free recoil exhibited the same first-step defect. The original whole-body ledger averages velocity across gravity and both impulses. Comparing with the split wall work requires the gravitational half-kick correction. The first audit omitted it, leaving a 4.83e−6 difference in this case. This term vanishes on the prescribed tests. These controls localize a mechanism in the shared operator. The original S1 histories lack the internal fields needed to apportion every joule retrospectively.
