# S5 log in UTC, 1 January 2027

02:12. Read the S3, S4 and Z5 reports. Confirmed clean branch at 84cbbc5e0. OAR lists the lead's 2137241 running on kraken-c10. Added explicit JOB and NODE handling for S5. Froze the plan before any run.

02:14–02:20. Pushed plan b24ba666a. Built SoftEntry under /tmp/keckj-splash-soft-s5-2137241 with the S3 stack and a private output probe. At 02:18 launched 23 A/B pairs including 1/30 on both steps at 12 R. Allowed CPUs 144–191, domains 6 and 7, 24 physical cores each. One bound worker per core on 23 per domain. Monitor PID 2980848, solver PIDs 2980850–2980895. Initial B joint sample on CPU 183 had 73,764 local and one remote anonymous page. Header passed style checks after whitespace formatting. Source inspection confirms the measured 15 ms and manual image reading. Looking for the endpoint rule.

02:22–02:25. The initial N8 B rate was about 10 s per step before peak work, too slow to count on 2,400 steps before 09:20. Checked OAR again. Dedicated job 2137613 started at 02:22 on kraken-c37 for 24 hours, 192 physical cores across domains 0–7. After staging, checked user, PID, executable and working directory and stopped only S5 workers 2980856–2980857 and 2980876–2980895 on c10. Compared their folders to scratch and moved them to interrupted. Relaunched those 22 cases unchanged on c37 at 02:23 with the same binary, monitor 465574 and workers 465576–465597. The other 24 continue on c10. Release only 2137613.

02:25. Source review complete. The authors timed contact by eye. No reproducible final-frame rule found. Keep each proxy conditional and withhold a B pass. Both thesis downloads returned 403. See [sources](s5-sources.md).

02:26. Added four diagnostic pairs before any new departures. At N4, 4 R and 25 μs refine only angular pitch to .04 and 1/30, or only first radial spacing to .08 and 1/15. These isolate the two contributions to pitch in the presence of the S3 grading. The joint decision rule stays fixed.

02:30. On c37 all 22 new runs reproduced the saved prefixes, including every complete trace row and the buffered sector bytes. All four live repeats matched their S3 traces to the current step. The extra eight controls started on c37 at 02:26, monitor 466838 and PIDs 466840–466847. Wrote the checks for all clocks, impulse, energy and archiving.
