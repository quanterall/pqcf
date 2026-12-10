# IERS Conventions (2010) tables used by pq_frames

Downloaded on 10 December 2026 from the IERS Conventions Centre,
https://iers-conventions.obspm.fr/content/chapter5/additional_info/ (G. Petit, B. Luzum (eds.), IERS Conventions
(2010), IERS Technical Note 36, chapter 5), unchanged:

- `tab5.3a.txt`: nutation in longitude, IAU 2000A_R06 (1320 + 38 terms, microarcseconds)
- `tab5.3b.txt`: nutation in obliquity, IAU 2000A_R06 (1037 + 19 terms)
- `tab5.2e.txt`: the non-polynomial part of the equation of the equinoxes (33 + 1 terms)

Earth orientation data (polar motion, UT1 − UTC) are not stored here: `pq_frames:read_eop/1` reads the IERS
`finals.all.iau2000.txt` (https://datacenter.iers.org/data/latestVersion/finals.all.iau2000.txt) or a file of the same
format that the user downloads.
- `Leap_Second.dat`: TAI − UTC since 1972 (IERS Bulletin C, https://hpiers.obspm.fr/iers/bul/bulc/Leap_Second.dat,
  downloaded 10 December 2026; its header states the file's validity date). `pq_timescales` reads it.
