import subprocess, sys, resource, time
t=time.time(); out=open(sys.argv[1],'w')
rc=subprocess.call(sys.argv[2:], stdout=out)
ru=resource.getrusage(resource.RUSAGE_CHILDREN)
print("rc %d wall %.1f s maxrss %.1f MB" % (rc, time.time()-t, ru.ru_maxrss/1024), file=sys.stderr)
