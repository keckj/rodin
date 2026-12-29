# Distributed under the Boost Software License, Version 1.0.
"""Spread a single running team over its domain's last-level caches."""
import os
import ast
from collections import defaultdict
from pathlib import Path
import sys
import time


def cache(cpu):
    path=Path(f"/sys/devices/system/cpu/cpu{cpu}/cache/index3/shared_cpu_list")
    return path.read_text().strip() if path.exists() else "domain"


batch=Path("runs")/sys.argv[1]
def main():
    allowed=ast.literal_eval(os.environ["CHECK_AFFINITY"])
    control=allowed[-1]
    pid=int(sys.argv[2])
    proc=Path("/proc")/str(pid)
    assert proc.stat().st_uid==os.getuid()
    assert (proc/"cwd").resolve()==batch.resolve()
    program=(batch/"program").read_text()
    assert (proc/"exe").resolve()==Path(program).resolve()
    tid_by_cpu={}
    for task in (proc/"task").iterdir():
        tid=int(task.name)
        cpu,=os.sched_getaffinity(tid)
        assert cpu not in tid_by_cpu
        tid_by_cpu[cpu]=tid
    domain,={n for n,c in allowed if c in tid_by_cpu}
    groups=defaultdict(list)
    for n,c in allowed:
        if n==domain and (n,c)!=control:
            groups[cache(c)].append(c)
    assert set(tid_by_cpu)<=set(c for g in groups.values() for c in g)
    targets=[g[j] for j in range(max(map(len,groups.values()))) for g in groups.values() if j<len(g)]
    target=set(targets[:len(tid_by_cpu)])
    print("domain",domain,"cache groups",dict(groups),"threads",tid_by_cpu,"targets",sorted(target))
    assert len(target)==len(tid_by_cpu)
    if "active" in sys.argv[3:]:
        # A Kokkos team can keep sleeping workers until all cases
        # finish. Move only busy threads, onto unassigned cores.
        def ticks():
            return {c:sum(map(int,(proc/"task"/str(t)/"stat").read_text().split()[13:15]))
                    for c,t in tid_by_cpu.items()}
        before=ticks()
        time.sleep(2)
        busy={c for c,t in ticks().items() if t-before[c]>os.sysconf("SC_CLK_TCK")}
        print("active",sorted(busy))
        target=set(tid_by_cpu)
        while busy:
            load={k:sorted(set(cpus)&busy) for k,cpus in groups.items()}
            heavy=max(groups,key=lambda k:len(load[k]))
            light=min(groups,key=lambda k:len(load[k]))
            free=set(groups[light])-target-tid_by_cpu.keys()
            if not free or len(load[heavy])<=len(load[light])+1:
                break
            src=max(load[heavy])
            busy.remove(src)
            target.remove(src)
            target.add(min(free))
            busy.add(min(free))
    # Keep every worker whose existing core is part of the target.
    for source,dest in zip(sorted(tid_by_cpu.keys()-target,reverse=True),sorted(target-tid_by_cpu.keys())):
        tid=tid_by_cpu[source]
        assert (proc/"task"/str(tid)).exists() and proc.joinpath("cwd").resolve()==batch.resolve()
        os.sched_setaffinity(tid,{dest})
        print("bound",tid,source,dest,os.sched_getaffinity(tid))
    print("control",control,flush=True)


if __name__=="__main__":
    main()
