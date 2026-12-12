"""Profile analysis and residual imaging on the fixed control series."""
from scripts.v22_support import run,one as support
from scripts.v22_states import one as states
from scripts.v22_images import one as images
from scripts.v22_geometry import one as geometry
def one(job):
    states(job)
    images(job)
    support(job)
    geometry(job)
if __name__=='__main__':run(one,'states')
