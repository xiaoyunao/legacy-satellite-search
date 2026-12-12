"""Process the remaining targets after native posterior calibration."""
from scripts.v22_refine import one as refine
from scripts.v22_states import one as bind
from scripts.v22_support import run
def task(job):
    refine(job)
    bind(job)
if __name__=='__main__':run(task,'states')
