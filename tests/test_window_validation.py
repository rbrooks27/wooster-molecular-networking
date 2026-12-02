from array import array
import math
from app.models import Spectrum
from app.window_validation import fixed_bin_indices, fixed_bin_spectrum, agreement


def fixture(mz, intensities, precursor=100.):
    return Spectrum('1',precursor,1.,1,'[M+H]+',array('d',mz),array('d',intensities))


def test_bin_boundary_and_ties():
    s=fixture([48.,49.,50.,51.],[10.,10.,8.,8.],precursor=200.)
    assert fixed_bin_indices(s,top_k=1)==(0,2)


def test_filter_order_does_not_refill_bins():
    s=fixture([75.,85.,90.],[5.,9.,10.])
    assert fixed_bin_indices(s,exclusion=20.,top_k=1,window_first=True)==()
    assert fixed_bin_indices(s,exclusion=20.,top_k=1,window_first=False)==(0,)


def test_normalization_and_immutability():
    s=fixture([25.,35.,60.],[1.,4.,9.],precursor=200.)
    p=fixed_bin_spectrum(s)
    assert p.raw_indices==(0,1,2)
    assert math.isclose(sum(w*w for w in p.weights),1.)
    assert list(s.intensity)==[1.,4.,9.]


def test_agreement_distinguishes_extra_and_missing():
    report=agreement({('1','2'):.8,('1','3'):.9},{('1','2'):.79,('2','3'):.8})
    assert report['shared_edges']==report['local_only_edges']==report['reference_only_edges']==1
    assert report['jaccard']==1/3
