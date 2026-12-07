"""Rule-based Salmonella pathogenicity island screening."""

from .models import Candidate, ScanResult
from .scanner import scan_genome

__all__ = ["Candidate", "ScanResult", "scan_genome"]
