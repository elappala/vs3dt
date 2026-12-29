"""Stop a download or a run that takes too long, and tell how far it is.

A thread cannot be ended from outside. The work therefore asks at short intervals whether it should stop. Work that does not belong
to a window with a Stop button never stops: check() does nothing there.
"""
import threading, time
from concurrent.futures import ThreadPoolExecutor

class Stopped(BaseException):
    """The user pressed Stop. Not an Exception, so that code that tries other sources after a failure does not carry on."""

class Token:
    """One job: whether it should stop, and a line on how far it is."""
    def __init__(self): self.event = threading.Event(); self.text = ""; self.start = time.time()
    def stop(self): self.event.set()
    @property
    def stopped(self): return self.event.is_set()

_here = threading.local()
def use(token): _here.token = token
def token(): return getattr(_here, "token", None)
def check():
    t = token()
    if t is not None and t.stopped: raise Stopped("Stopped")
def status(text):
    check(); t = token()
    if t is not None: t.text = text
def pause(seconds):
    t = token()
    if t is None: time.sleep(seconds)
    else: t.event.wait(seconds); check()
def pool(n): return ThreadPoolExecutor(n, initializer=use, initargs=(token(),))      # its threads belong to the same job
