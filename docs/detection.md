# Star Detection (the plate-solving detector)

This is how `ImageAnalyzer::detect_fast`, `detect_fast_data` and `detect_fast_raw` find
stars. The measurement (`star_measure`, `rustafits analyze`) has a detector of its own,
described in the documentation of `star_measure::seeds`.

A single global threshold behaves badly on exactly the frames a solver most needs: it
either drowns in the diffuse light of a bright nebula or galaxy, or thresholds
that diffuse light itself as one giant blob. Long-focal-length and
extended-object fields under-detect either way.

It deepens adaptively instead:

1. **Falling-threshold ladder with an occupancy mask.** Bright stars are found
   first at a high, star-count-derived level and their `3 * HFD` disks marked
   claimed; progressively lower thresholds then add only fainter, not-yet-claimed
   stars. The deepest pass recomputes background and noise on a 12xN mesh, so a
   faint star sitting *on top of* nebulosity clears a local threshold rather than
   a global one.
2. **Saturation-aware level clip**, `level = max(3.5 sigma, level - bg - 1)`, so
   a flat-topped saturated core still presents supra-threshold pixels and gets
   detected and centroided instead of vanishing.
3. **MAD-annulus local background and a shrink-to-symmetry flux-weighted
   centroid**, with a >=2/4 cross-neighbour hot-pixel gate and `snr > 10`,
   `hfd in (hfd_min, 30]` accept tests — clean centroids on a contaminated or
   gradient background.

Background for the ladder comes from the **histogram mode**, not a mean: a mean
chases the bright extended light of a nebula, the mode does not. Noise is a
3-sigma-clipped RMS about that background.

### The star cap is applied after a full scan

`max_stars` caps the *result*, not the scan. Each ladder level completes its
whole-frame scan before the between-level count check, bounded only by a safety
budget of `max(64 * max_stars, 8192)` detections.

So the stars of a dense frame come from the whole image. Stopping at `max_stars` would
return only the stars of its first rows, which is a poor basis for a plate solution.

### What it reports

`FastStar` carries `x`/`y` (pass-1 intensity-weighted, or PSF-refined under
`with_centroid_refine`), `raw_x`/`raw_y` (always the unrefined pass-1 value),
`peak`, `flux`, `eccentricity` (from intensity-weighted second moments over a stamp that
follows the star's size: 0 is round, approaching 1 is a streak) and `snr` — the aperture-photometry SNR
`flux / sqrt(flux + pi r^2 sigma^2)`. SNR is what separates a compact source from
extended structure carrying high flux over a large aperture, so a solver can
re-rank its quad pool by it instead of by flux alone, where galaxy and nebula
knots crowd the top.
