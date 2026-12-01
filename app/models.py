"""Analytical records. Feature IDs are scoped to a single imported dataset."""
from array import array
from dataclasses import dataclass


@dataclass(frozen=True, slots=True)
class Sample:
    name: str
    file_type: str
    sample_class: str
    injection_order: int


@dataclass(frozen=True, slots=True)
class Feature:
    id: str
    mz: float
    rt_min: float
    polarity: str
    adduct: str
    annotation: str | None
    msms_included: bool
    abundances: dict[str, float | None]
    metadata: dict[str, str | None]


@dataclass(frozen=True, slots=True)
class Spectrum:
    feature_id: str
    precursor_mz: float
    rt_min: float
    charge: int
    adduct: str
    fragment_mz: array
    intensity: array

    @property
    def peak_count(self) -> int:
        return len(self.fragment_mz)


@dataclass(frozen=True, slots=True)
class Dataset:
    features: dict[str, Feature]
    spectra: dict[str, Spectrum]
    samples: tuple[Sample, ...]
    provenance: dict

    def summary(self) -> dict:
        return {
            "features": len(self.features),
            "features_with_msms": len(self.spectra),
            "features_without_msms": len(self.features) - len(self.spectra),
            "fragment_peaks": sum(s.peak_count for s in self.spectra.values()),
            "sample_columns": len(self.samples),
            "blank_columns": sum(s.file_type.lower() == "blank" for s in self.samples),
            "polarities": sorted({f.polarity for f in self.features.values()}),
            "provenance": self.provenance,
        }
