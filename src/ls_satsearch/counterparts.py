"""Membership and SDSS clean-photometry rules used in the fixed-position follow-up."""
import numpy as np

def member_after_association(p, association, joint_posterior):
    """Return P(member | data), including members with an unrelated counterpart."""
    pa = np.asarray(p) * association
    unmatched = np.divide(p * (1-association), 1-pa,
                          out=np.zeros_like(pa, dtype=float), where=pa < 1)
    return joint_posterior + (1-joint_posterior) * unmatched

def sdss_stellar_clean(flags1, flags2, mag_error):
    """Per-band clean stellar photometry (SDSS SkyServer 'Clean photometry')."""
    word = ((np.asarray(flags1,dtype=np.int64) & 0xffffffff)
            | ((np.asarray(flags2,dtype=np.int64) & 0xffffffff) << 32))
    return (((word & 0x10000000) != 0) & ((word & 0x8100000c00a4) == 0)
            & (((word & 0x400000000000) == 0) | (mag_error <= .2))
            & (((word & 0x100000000000) == 0) | ((word & 0x1000) == 0)))

