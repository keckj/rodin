# F3 log in UTC

1 January 2027, 13:53. Clean skipping-ball-fold at 28f600fde. Read F3 and E1. No project allocation in oarstat -u. Submitted hysop job 2137915 for a dedicated 96-core node and 24 hours. Waiting. The reservation waits for a new /hoyt/keckj/splash-fold/f3/ready file and then runs the batch supervisor independently of the workstation. Earlier archives are read only.

Recovery starts with oarstat -fj 2137915. If running, set JOB=2137915 and NODE to the assigned host. Use ./on.sh from the fold work directory. Check queue, logs, worker PIDs, completed results, scratch and git before any submission. Never restart a live or finished case.
