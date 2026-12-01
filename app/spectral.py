"""Independent GNPS-inspired spectral scoring; not GNPS implementation parity."""
from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from heapq import nlargest
from itertools import groupby
import math
from app.models import Spectrum

ALGORITHM_VERSION = 'wooster-greedy-cosine-v1'


@dataclass(frozen=True, slots=True)
class PreprocessingConfig:
    precursor_exclusion_da: float = 17.0
    window_half_width_da: float = 50.0
    window_top_peaks: int = 6
    min_peak_intensity: float = 0.0
    intensity_power: float = 0.5

    def __post_init__(self):
        for name in ('precursor_exclusion_da', 'min_peak_intensity'):
            v = getattr(self, name)
            if not math.isfinite(v) or v < 0:
                raise ValueError(f'{name} must be finite and nonnegative')
        if not math.isfinite(self.window_half_width_da) or self.window_half_width_da <= 0:
            raise ValueError('window half width must be finite and positive')
        if type(self.window_top_peaks) is not int or self.window_top_peaks < 1:
            raise ValueError('window top peaks must be a positive integer')
        if self.intensity_power not in (0.5, 1.0):
            raise ValueError('intensity power must be 0.5 or 1.0')


@dataclass(frozen=True, slots=True)
class ScoringConfig:
    fragment_tolerance_da: float = 0.05
    method: str = 'modified_cosine'

    def __post_init__(self):
        if not math.isfinite(self.fragment_tolerance_da) or self.fragment_tolerance_da <= 0:
            raise ValueError('fragment tolerance must be finite and positive')
        if self.method not in ('cosine', 'modified_cosine'):
            raise ValueError('unsupported similarity method')


@dataclass(frozen=True, slots=True)
class ProcessedSpectrum:
    feature_id: str
    precursor_mz: float
    charge: int
    mz: tuple[float, ...]
    weights: tuple[float, ...]
    raw_indices: tuple[int, ...]
    raw_peak_count: int
    preprocessing: PreprocessingConfig

    @property
    def peak_count(self):
        return len(self.mz)


@dataclass(frozen=True, slots=True)
class PeakMatch:
    source_index: int
    target_index: int
    source_mz: float
    target_mz: float
    shift_da: float
    mass_error_da: float
    contribution: float


@dataclass(frozen=True, slots=True)
class SimilarityResult:
    source: str
    target: str
    score: float
    effective_method: str
    matches: tuple[PeakMatch, ...]

    @property
    def matched_peaks(self):
        return len(self.matches)


def preprocess(spectrum: Spectrum, config=PreprocessingConfig()) -> ProcessedSpectrum:
    """Exact centered-window top-k with bin preselection, then L2 normalization.

    Peaks in a bin of width W are within W of each other, so only its top-k
    can qualify. The final rank is evaluated against the entire centered window.
    Ties favor earlier input indices. The imported arrays are not modified.
    """
    if len(spectrum.fragment_mz) != len(spectrum.intensity):
        raise ValueError('fragment and intensity arrays differ in length')
    if not math.isfinite(spectrum.precursor_mz) or spectrum.precursor_mz <= 0 or not spectrum.charge:
        raise ValueError('invalid precursor metadata')
    masses, intensities, raw = [], [], []
    previous = -math.inf
    for i, (mz, intensity) in enumerate(zip(spectrum.fragment_mz, spectrum.intensity)):
        if not math.isfinite(mz) or mz <= 0 or mz < previous or not math.isfinite(intensity) or intensity < 0:
            raise ValueError('invalid or unsorted fragment peak')
        previous = mz
        if intensity <= 0 or intensity < config.min_peak_intensity or abs(mz-spectrum.precursor_mz) <= config.precursor_exclusion_da:
            continue
        masses.append(mz)
        intensities.append(intensity)
        raw.append(i)
    width, k = config.window_half_width_da, config.window_top_peaks
    kept = []
    for _, indices in groupby(range(len(raw)), key=lambda i: math.floor(masses[i]/width)):
        for i in nlargest(k, indices, key=lambda j: (intensities[j], -j)):
            lo = bisect_left(masses, masses[i]-width)
            hi = bisect_right(masses, masses[i]+width)
            rank = 0
            for j in range(lo, hi):
                if intensities[j] > intensities[i] or (intensities[j] == intensities[i] and j < i):
                    rank += 1
                    if rank >= k:
                        break
            if rank < k:
                kept.append(i)
    kept.sort()
    maximum = max((intensities[i] for i in kept), default=1.0)
    weights = [(intensities[i]/maximum)**config.intensity_power for i in kept]
    norm = math.sqrt(math.fsum(w*w for w in weights))
    return ProcessedSpectrum(spectrum.feature_id, spectrum.precursor_mz, spectrum.charge,
                             tuple(masses[i] for i in kept), tuple(w/norm for w in weights) if norm else (),
                             tuple(raw[i] for i in kept), spectrum.peak_count, config)


def compare(a: ProcessedSpectrum, b: ProcessedSpectrum, config=ScoringConfig()) -> SimilarityResult:
    """One-to-one greedy alignment by descending normalized intensity product.

    Canonical IDs ensure symmetry. Shifted alignment is restricted to same-
    polarity singly charged ions. Other same-polarity pairs use direct cosine.
    Unmatched peaks remain in the norm. No precursor or RT proximity gate.
    """
    if a.feature_id == b.feature_id:
        raise ValueError('self comparisons are not network relationships')
    if a.preprocessing != b.preprocessing:
        raise ValueError('cannot compare different preprocessing settings')
    if (a.charge > 0) != (b.charge > 0):
        raise ValueError('opposite-polarity comparisons are unsupported')
    if a.feature_id > b.feature_id:
        a,b = b,a
    shifted = config.method == 'modified_cosine' and abs(a.charge) == abs(b.charge) == 1
    shift = b.precursor_mz-a.precursor_mz if shifted else 0.0
    offsets = (0.0, shift) if shift else (0.0,)
    candidates = {}
    tol = config.fragment_tolerance_da + 1e-12
    for i,mz in enumerate(a.mz):
        for offset in offsets:
            center = mz+offset
            for j in range(bisect_left(b.mz, center-tol), bisect_right(b.mz, center+tol)):
                error = b.mz[j]-center
                if abs(error) > tol:
                    continue
                rank = (-a.weights[i]*b.weights[j], abs(error), offset != 0, i,j,offset,error)
                key = (i,j)
                if key not in candidates or rank < candidates[key]:
                    candidates[key] = rank
    used_a, used_b, matches = set(), set(), []
    for neg,_,_,i,j,offset,error in sorted(candidates.values()):
        if i in used_a or j in used_b:
            continue
        used_a.add(i)
        used_b.add(j)
        matches.append(PeakMatch(a.raw_indices[i], b.raw_indices[j], a.mz[i], b.mz[j], offset,error,-neg))
    return SimilarityResult(a.feature_id,b.feature_id,min(1.,math.fsum(m.contribution for m in matches)),
                            'modified_cosine' if shifted else 'cosine',tuple(matches))
