import os, sys, subprocess
log=sys.argv[1]; cmd=sys.argv[2:]
pid=os.fork()
if pid==0:
    os.setsid()
    pid2=os.fork()
    if pid2>0: os._exit(0)
    fd=os.open(log, os.O_WRONLY|os.O_CREAT|os.O_APPEND, 0o644)
    os.dup2(fd,1); os.dup2(fd,2)
    devnull=os.open('/dev/null', os.O_RDONLY); os.dup2(devnull,0)
    os.execvp(cmd[0], cmd)
    os._exit(127)
os.waitpid(pid,0)
print('daemon launched', log)
