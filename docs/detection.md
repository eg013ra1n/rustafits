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
3. **A star is measured about its own centre.** The scan meets a star at its upper edge, for a bright one many pixels from
   the middle. From there the aperture moves onto the centroid of the light inside it until it stays where it is, and the
   peak, the flux, the SNR and the HFD are taken there. Sky and noise are the median and the MAD of an annulus of 14 to 17 px.
   A cross-neighbour gate (2 of 4) keeps hot pixels out, and a star has `snr > 10` and `hfd in (hfd_min, 30]`.

Background for the ladder comes from the **histogram mode**, not a mean: a mean
chases the bright extended light of a nebula, the mode does not. Noise is a
3-sigma-clipped RMS about that background.

### Any unit is read as camera counts

The levels, the histogram (bins 1 to 64999) and the smallest noise are in 16-bit counts. An image in another unit is
brought to counts first, by one factor and, where needed, one offset; `peak`, `flux`, `background` and `noise` are given
back in the image's own unit.

- **Values from 0 to 1** are multiplied by 65535. Whether a float image is in that range is told from its values: it is in
  counts when more than 1 pixel in 1000 stands above 2 (the rule of `scale::float`), when more than 1 in 1000 stands below
  -2, or when all are whole numbers. The rule's limit: a float image in counts whose sky lies within 2 counts of 0, with
  fractions and so little noise and so few stars that neither share is reached, reads as 0 to 1. Its stars are found all
  the same, but their SNR is computed for another count, so the faintest of the list may differ. `detect_fast` reads an
  XISF file as counts whatever its values are, since the reader has scaled it; `detect_fast_raw` and `detect_fast_data`
  get pixels only and go by the values.
- **A sky at or above 65000** that covers at least half of the image is scaled into the middle of the histogram.
- **A sky less than 3 sigma above zero**, or below it, in an image with negative values is lifted by a pedestal. The pixels of
  exactly 0 then get the level of the sky where they would stand out above it.

The sky and its noise are the median and the MAD of about 65000 pixels. An image whose sky lies inside the range is read
as it is. Pixels of exactly 0 (the empty border of an aligned frame) and pixels that are no finite number are not counted.
An integer image clipped at 0 has lost the lower half of its noise: its background and noise stay a little off.

### The aperture and the centre of a star

The aperture grows ring by ring from the pixel it is centred on, and ends where the mean of the next ring falls to a tenth
of the highest pixel, or at 14 px. So it holds one star and ends in the gap before a neighbour. The centroid is the mean
position of the pixels in it that stand more than 3 sigma above the sky, weighted by their light: the moment centre with a
threshold of Stone (1989). Moving the window onto its own centroid until the two agree is the mean shift of Fukunaga and
Hostetler (1975). For a star that stands alone the result does not depend on which of its pixels was met first.

A found star claims the disc of `3 * HFD` about it. A pixel in the disc that is brighter than the star by more than 3 sigma
of the sky stays free: it is another star's, and a faint star met first must not hide its bright neighbour.

What it cannot do: a star whose clipped middle is wider than the aperture (a radius over 14 px) shows no edge from inside, so
its centre can be off by some pixels and its flux is a part of its light. Two stars closer than about 3 FWHM are often one
detection: at the brighter one's place, or between two equal ones. A trail longer than the aperture is found in pieces, each
with an eccentricity near 1.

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

### References

- K. Fukunaga, L. D. Hostetler, "The estimation of the gradient of a density function, with applications in pattern
  recognition", IEEE Transactions on Information Theory 21 (1975), 32-40.
- R. C. Stone, "A Comparison of Digital Centering Algorithms", The Astronomical Journal 97 (1989), 1227.
