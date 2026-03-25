#!/usr/bin/env python3
"""
Use: python proc_killer.py 'ANY-CMD'
Matches if 'ANY-CMD' appears in the full cmdline OR equals the executable name.
"""

import psutil
import sys
import os
import signal
import time

# ---- args (unchanged) ----
if len(sys.argv) < 2:
    print("Usage: python proc_killer.py 'ANY-CMD'")
    sys.exit(1)

search_cmd = sys.argv[1]
timeout = 3.0  # seconds to wait after SIGTERM before SIGKILL
me = os.getpid()

def safe_cmdline(p):
    try:
        return " ".join(p.cmdline())
    except Exception:
        return ""

def matches(p):
    try:
        if p.pid == me:
            return False
        # match by executable name OR substring in full cmdline
        if p.name() == search_cmd:
            return True
        if search_cmd in safe_cmdline(p):
            return True
    except (psutil.NoSuchProcess, psutil.AccessDenied, psutil.ZombieProcess):
        return False
    return False

def kill_tree(p, timeout_sec):
    # Prefer killing the whole process group
    try:
        pgid = os.getpgid(p.pid)
        try:
            os.killpg(pgid, signal.SIGTERM)
        except ProcessLookupError:
            return
        waited = 0.0
        while p.is_running() and waited < timeout_sec:
            time.sleep(0.1)
            waited += 0.1
        if p.is_running():
            try:
                os.killpg(pgid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        return
    except Exception:
        # Fallback: kill children then parent
        try:
            children = p.children(recursive=True)
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            children = []
        for c in children:
            try: c.terminate()
            except Exception: pass
        try:
            psutil.wait_procs(children, timeout=timeout_sec)
        except Exception:
            pass
        for c in children:
            try: 
                if c.is_running(): c.kill()
            except Exception: 
                pass
        try: p.terminate()
        except Exception: pass
        try:
            p.wait(timeout=timeout_sec)
        except Exception:
            try: p.kill()
            except Exception: pass

# ---- find ----
pids = []
for p in psutil.process_iter(attrs=["pid", "name", "cmdline", "username"]):
    if matches(p):
        pids.append(p.info["pid"])

if not pids:
    print("No matching processes found.")
    sys.exit(0)

# ---- terminate/kill ----
for pid in pids:
    try:
        p = psutil.Process(pid)
        print(f"Attempting to terminate PID {pid}: {p.username()} {p.name()} :: {safe_cmdline(p)}")
        kill_tree(p, timeout)
        if p.is_running():
            print(f"! Still running PID {pid} (insufficient perms, uninterruptible I/O, or different namespace).")
        else:
            print(f"✓ Killed PID {pid}")
    except psutil.NoSuchProcess:
        print(f"Process {pid} does not exist.")
    except psutil.AccessDenied:
        print(f"Access denied to terminate PID {pid}. Try running with sudo.")
    except Exception as e:
        print(f"Unexpected error while terminating PID {pid}: {e}")

print("All matching processes processed.")
