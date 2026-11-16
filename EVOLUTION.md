# How the mapping changed

This is the plain-language history of the test runs: what we started with, what went wrong, what we tried, and how well it worked. The maps are in [`arkansas/`](arkansas/) and [`sarah/`](sarah/). The technical notes are in [`TROUBLESHOOTING.md`](TROUBLESHOOTING.md).

Each run starts from a point, a date, and an approximate acreage. No one supplies a burn perimeter. The outline is what free Sentinel-2 and Landsat images can see from the top of the canopy. Reported acres only set how far around the point to look. They are not a score.

## Sarah 1 — Independence Lake, March 2024

Folder: [`sarah/sarah_1`](sarah/sarah_1). One burn, about 200 acres reported, at about 7,000 feet.

The first partner test. Snow covered the unit for the 45 days after ignition, so every post-fire image was thrown out. With nothing left to map, the program crashed while writing the file, and the automated run still showed a green check with an empty zip.

Snow no longer drops a whole scene, and a burn that produces no map now fails the run in the open. After that fix the map is 0.5 acres. The ground was hidden. That is a real limit of a winter mountain burn, not a bug that further tuning will remove.

## Sarah 2 — four Sierra burns, first complete pass

Folder: [`sarah/sarah_2`](sarah/sarah_2). October burns near Independence Lake, about 93, 32, 11, and 37 acres reported.

| Burn | Reported | Best effort | What the map did |
|---|---|---|---|
| burn_2 | ~93 ac | 0 ac | Landsat drew 63 acres along the lake shore. The lake level had changed between the before and after images. |
| burn_3 | ~32 ac | no map | The satellite archive had a brief outage and the burn stopped. |
| burn_4 | ~11 ac | 2.2 ac | A real small patch, labeled "not detected" because of a 1-hectare cutoff. |
| burn_5 | ~37 ac | 1.8 ac | Same cutoff. Most of a larger Sentinel-2 outline was cloud and snow far from the point. |

Water and a short shoreline buffer are now masked, so a dropping lake is not called a burn. Archive requests are retried. Anything the mapper keeps, down to about half an acre, is reported as mapped instead of "not detected."

## Sarah 3 — trying to see more of the burn, and one false explosion

Folder: [`sarah/sarah_3`](sarah/sarah_3). Same four burns.

Two things were throwing away real burn. A cleanup step erased any scar only one or two pixels wide before measuring it. The after image used only the first few clear days, so needles that browned two to six weeks later were missed.

Loosening those rules without requiring the change to fall on the burn date was tried and rejected. burn_4 grew to 313 acres and burn_5 to 1,000 acres. The version kept here grows at most 40 meters from a core seed and still requires the date to match.

| Burn | Reported | Best effort | Snapped to roads and ridges |
|---|---|---|---|
| burn_2 | ~93 ac | 2.1 ac | 0.5 ac |
| burn_3 | ~32 ac | 4.9 ac | 3.7 ac |
| burn_4 | ~11 ac | 3.4 ac | 1.3 ac |
| burn_5 | ~37 ac | 91.8 ac | 89.5 ac |

burn_2, burn_3, and burn_4 moved in the right direction and stayed small. burn_5 was too big. In late October the north- and east-facing slopes darken, and meadows cure, and both look a bit like fire.

## Arkansas 1 — six burns with that same method

Folder: [`arkansas/ark_1`](arkansas/ark_1). The Nature Conservancy burns from January through June 2026, about 90 to 200 acres, mostly closed forest.

| Burn | Reported | Best effort |
|---|---|---|
| AR Oak, west unit | ~120 ac | 42 ac |
| Lorance Creek, north | ~90 ac | 41 ac |
| Rattlesnake Ridge | ~135 ac | 65 ac |
| Prairie Ridge, north | ~130 ac | 100 ac |
| Felsenthal, Dollar Junction | ~200 ac | 146 ac |
| Dunahoo | ~110 ac | 55 ac |

The outlines sat on the recorded points. Under closed canopy the mapper still saw only part of the unit. Prairie Ridge and Felsenthal, where the canopy change was stronger, came closest to the reported size.

## Sarah 4 and Arkansas 2 — same stand, then a tighter line

Folders: [`sarah/sarah_4`](sarah/sarah_4) and [`arkansas/ark_2`](arkansas/ark_2).

The autumn false burn on burn_5, and the closed-canopy misses in Arkansas, were treated together. Hill shading is taken out of each image. Black char is separated from leaves and grass that simply cured. Landsat temperature is a small confirmation: warm char is boosted a little, and cold shadows are thrown out. Tree-canopy cover scales a weak signal where char also increased. Growth stays inside the same vegetation stand as the recorded point. Small burns get a smaller search circle, so a 10-acre fire is not compared with hills a kilometer away.

That step, before the tightening below, brought Sarah to about 8, 9, 24, and 22 acres, and Arkansas to about 99, 61, 109, 102, 203, and 117 acres. The Arkansas gain was under 80 to 90 percent canopy, and it did not run away across the landscape.

Three further limits came from looking at those maps.

The two 2025 Sierra burns already had a full 45 days of images and were still far short of the reported acres. The summer before each fire was compared with the following summer, which is when delayed crown death would show up. It added about an acre. The rest of those units did not lose green the next year either. Waiting longer than 45 days is not the missing piece, and at this elevation a longer wait runs into snow.

Pixels below a burn index of 0.10 are left out of the outline. They were the "unburned / very low" class being counted as burned. burn_4, which had swollen to 24 acres against about 11 reported, came back to 11 acres. burn_5 went from 22 acres to 16.

Open water, ground that was already bare, and any separate patch more than 400 meters from the recorded point are left out. On Felsenthal some of the satellite outlines had been sitting on ponds and a mine. The best-effort map there is now one outline of 187 acres on the recorded point, down from 203. The other five Arkansas burns in `ark_2` were not re-run, so their acreages are still the stand-matching results above. Their map pages were only redrawn.

Current Sarah best effort:

| Burn | Reported | Best effort | Snapped |
|---|---|---|---|
| burn_2 (8 Oct 2025) | ~93 ac | 9.6 ac | 5.8 ac |
| burn_3 (21 Oct 2025) | ~32 ac | 9.3 ac | 9.1 ac |
| burn_4 (27 Oct 2026) | ~11 ac | 10.9 ac | 10.8 ac |
| burn_5 (28 Oct 2026) | ~37 ac | 15.8 ac | 26.8 ac |

On the latest Sarah maps, active-fire detections that fall inside the search area but outside the canopy scar are marked with red triangles. burn_2 has none nearby. Its 27 detections are a different fire, at least 23 kilometers away.

## Tried, and not used to draw the line

Sentinel-1 radar is downloaded in an older part of the code and is not used for the outline. It sees canopy structure and soil moisture. A surface fire that leaves the trees standing barely changes it, and open water is one of the things it gets wrong. That would have made the Felsenthal ponds worse.

Landsat's thermal band is already in the score as that small warm-versus-cold check. The pixels are 100 meters across. They measure the top of a living canopy, not the forest floor. They cannot outline these burns on their own.

## Where this leaves it

The drawn line is the canopy scar. A cool understory burn that does not change the crowns, which is most of burn_2 and burn_3, will stay smaller than the reported unit. The next useful step for a practitioner is to compare that scar with what they know on the ground, not to lower the threshold until the acres match.
