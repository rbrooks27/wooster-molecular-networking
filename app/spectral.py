"""Independent GNPS-inspired spectral scoring; not GNPS implementation parity."""
from bisect import bisect_left, bisect_right
from dataclasses import dataclass, fields
from heapq import nlargest
from itertools import groupby
import math
from app.models import Spectrum

ALGORITHM_VERSION = 'wooster-greedy-cosine-v1'
CENTERED_PROFILE = 'wooster-centered-v1'
FIXED_BIN_PROFILE = 'gnps-compatible-experimental-v1'
PREPROCESSING_PROFILES = (CENTERED_PROFILE, FIXED_BIN_PROFILE)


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
class FixedBinPreprocessingConfig:
    """Source-informed fixed bins; compatibility is experimental, not universal."""
    precursor_exclusion_da: float = 20.0
    window_bin_width_da: float = 50.0
    window_top_peaks: int = 6
    min_peak_intensity: float = 0.0
    intensity_power: float = 0.5
    window_first: bool = True

    def __post_init__(self):
        # Reuse numerical validation without treating a bin width as a centered window.
        PreprocessingConfig(self.precursor_exclusion_da, self.window_bin_width_da,
                            self.window_top_peaks, self.min_peak_intensity, self.intensity_power)
        if type(self.window_first) is not bool:
            raise ValueError('window_first must be a boolean')


def preprocessing_config(profile=CENTERED_PROFILE, *, intensity_power=0.5):
    """Construct a named preset. The selected parameters are exported separately."""
    if profile == CENTERED_PROFILE:
        return PreprocessingConfig(intensity_power=intensity_power)
    if profile == FIXED_BIN_PROFILE:
        return FixedBinPreprocessingConfig(intensity_power=intensity_power)
    raise ValueError('unknown preprocessing profile')


def preprocessing_profile(config):
    if type(config) is PreprocessingConfig:
        return CENTERED_PROFILE
    if type(config) is FixedBinPreprocessingConfig:
        return FIXED_BIN_PROFILE
    raise ValueError('unsupported preprocessing configuration')


def parse_preprocessing(parameters):
    """Read legacy centered artifacts and explicitly versioned profile artifacts."""
    profile = parameters.get('preprocessing_profile', CENTERED_PROFILE)
    classes = {CENTERED_PROFILE: PreprocessingConfig, FIXED_BIN_PROFILE: FixedBinPreprocessingConfig}
    if profile not in classes:
        raise ValueError('unknown preprocessing profile')
    cls = classes[profile]
    values = parameters['preprocessing']
    if not isinstance(values, dict) or values.keys() != {f.name for f in fields(cls)}:
        raise ValueError('preprocessing parameters do not match the declared profile')
    return cls(**values)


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
    preprocessing: PreprocessingConfig | FixedBinPreprocessingConfig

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
    """Preprocess using the selected versioned window semantics.

    Centered-window top-k uses bin preselection, then L2 normalization.

    Peaks in a bin of width W are within W of each other, so only its top-k
    can qualify. The final rank is evaluated against the entire centered window.
    Ties favor earlier input indices. The imported arrays are not modified.
    """
    if type(config) is FixedBinPreprocessingConfig:
        return _preprocess_fixed_bins(spectrum, config)
    if type(config) is not PreprocessingConfig:
        raise ValueError('unsupported preprocessing configuration')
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


def fixed_bin_indices(spectrum: Spectrum, config=FixedBinPreprocessingConfig()):
    """Top-k by intensity in absolute half-open bins; ties use raw index.

    When window_first is true, excluded precursor-region peaks are removed
    after ranking, without refilling the bin. Preserve original peak indices.
    """
    if len(spectrum.fragment_mz) != len(spectrum.intensity):
        raise ValueError('fragment and intensity arrays differ in length')
    if not math.isfinite(spectrum.precursor_mz) or spectrum.precursor_mz <= 0 or not spectrum.charge:
        raise ValueError('invalid precursor metadata')
    mz, intensity = spectrum.fragment_mz, spectrum.intensity

    def eligible():
        previous = -math.inf
        for i, (mass, value) in enumerate(zip(mz, intensity)):
            if not math.isfinite(mass) or mass <= 0 or mass < previous or not math.isfinite(value) or value < 0:
                raise ValueError('invalid or unsorted fragment peak')
            previous = mass
            if value > 0 and value >= config.min_peak_intensity and (config.window_first or abs(mass-spectrum.precursor_mz) > config.precursor_exclusion_da):
                yield i

    selected = []
    for _, group in groupby(eligible(), key=lambda i: math.floor(mz[i]/config.window_bin_width_da)):
        for i in nlargest(config.window_top_peaks, group, key=lambda i: (intensity[i], -i)):
            if not config.window_first or abs(mz[i]-spectrum.precursor_mz) > config.precursor_exclusion_da:
                selected.append(i)
    return tuple(sorted(selected))


def _preprocess_fixed_bins(spectrum, config):
    indices = fixed_bin_indices(spectrum, config)
    maximum = max((spectrum.intensity[i] for i in indices), default=1.)
    weights = [(spectrum.intensity[i]/maximum)**config.intensity_power for i in indices]
    norm = math.sqrt(math.fsum(w*w for w in weights))
    return ProcessedSpectrum(spectrum.feature_id, spectrum.precursor_mz, spectrum.charge,
                             tuple(spectrum.fragment_mz[i] for i in indices),
                             tuple(w/norm for w in weights) if norm else (),
                             indices, spectrum.peak_count, config)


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
