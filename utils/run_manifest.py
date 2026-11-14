"""
Run Manifest Generator for GeneVariantFetcher

Creates and manages run_manifest.json files that provide complete metadata
about the execution of a gene variant extraction workflow.
"""

import json
import logging
import uuid
from datetime import datetime
from pathlib import Path

logger = logging.getLogger(__name__)


class RunManifest:
    """Manages the run manifest for workflow execution tracking."""

    def __init__(self, output_dir: Path, gene_symbol: str):
        """
        Initialize a new run manifest.

        Args:
            output_dir: The output directory for this run
            gene_symbol: The gene being processed
        """
        self.output_dir = Path(output_dir)
        self.gene_symbol = gene_symbol
        self.run_id = str(uuid.uuid4())
        self.manifest_file = self.output_dir / "run_manifest.json"

        # Initialize basic manifest structure
        self.data = {
            "run_id": self.run_id,
            "gene_symbol": gene_symbol,
            "start_timestamp": datetime.now().isoformat(),
            "end_timestamp": None,
            "duration_seconds": None,
            "status": "running",
            "config": {},
            "statistics": {
                "pmids_discovered": 0,
                "pmids_filtered_out": 0,
                "pmids_passed_filters": 0,
                "papers_downloaded": 0,
                "papers_download_failed": 0,
                "papers_extracted": 0,
                "papers_from_fulltext": 0,
                "papers_from_abstract_only": 0,
                "papers_extraction_failed": 0,
                "total_variants_found": 0,
                "variants_with_penetrance_data": 0,
                "total_carriers_observed": 0,
                "total_affected_carriers": 0,
                "success_rate": "0%",
            },
            "output_locations": {},
            "errors": [],
            "warnings": [],
            "cli_arguments": {},
            "environment": {
                "python_version": "",
                "gvf_version": "",
                "hostname": "",
                "working_directory": "",
            },
        }

    def set_config(self, **kwargs) -> None:
        """Set configuration parameters from CLI arguments."""
        self.data["config"].update(kwargs)
        self.data["cli_arguments"] = kwargs.copy()

    def update_statistics(self, **kwargs) -> None:
        """Update statistics with final workflow metrics."""
        self.data["statistics"].update(kwargs)

    def update_output_locations(self, **kwargs) -> None:
        """Update output file locations."""
        self.data["output_locations"].update(kwargs)

    def add_error(self, error: str) -> None:
        """Add an error to the manifest."""
        self.data["errors"].append(
            {"timestamp": datetime.now().isoformat(), "message": str(error)}
        )

    def add_warning(self, warning: str) -> None:
        """Add a warning to the manifest."""
        self.data["warnings"].append(
            {"timestamp": datetime.now().isoformat(), "message": str(warning)}
        )

    def update_status(self, status: str) -> None:
        """Update the overall run status."""
        self.data["status"] = status

    def save(self) -> Path:
        """Save the manifest to disk and return the file path."""
        self.data["updated_at"] = datetime.now().isoformat()

        with open(self.manifest_file, "w") as f:
            json.dump(self.data, f, indent=2)

        logger.info(f"Saved run manifest: {self.manifest_file}")
        return self.manifest_file

    def finalize(self, success: bool = True) -> Path:
        """
        Finalize the manifest with completion status and timings.

        Args:
            success: Whether the workflow completed successfully

        Returns:
            Path to the manifest file
        """
        self.data["end_timestamp"] = datetime.now().isoformat()
        start_time = datetime.fromisoformat(self.data["start_timestamp"])
        end_time = datetime.fromisoformat(self.data["end_timestamp"])
        duration = int((end_time - start_time).total_seconds())

        self.data["duration_seconds"] = duration
        self.data["status"] = "completed" if success else "failed"

        return self.save()


class RunManifestManager:
    """Static helper methods for run manifest management."""

    @staticmethod
    def create_for_workflow(gene_symbol: str, output_dir: str) -> "RunManifest":
        """
        Create a new run manifest for a gene workflow.

        Args:
            gene_symbol: Gene symbol being processed
            output_dir: Output directory for this run

        Returns:
            New RunManifest instance
        """
        output_path = Path(output_dir)
        manifest = RunManifest(output_path, gene_symbol)

        # Set environment information
        import socket
        import sys
        from importlib.metadata import PackageNotFoundError, version

        try:
            gvf_version = version("genevariantfetcher")
        except PackageNotFoundError:
            gvf_version = "development"

        manifest.data["environment"].update(
            {
                "python_version": sys.version,
                "gvf_version": gvf_version,
                "hostname": socket.gethostname(),
                "working_directory": str(Path.cwd()),
            }
        )

        # Reproducibility provenance: git SHA, prompt/extractor content hash,
        # resolved model routing, dependency-lock hash. Best-effort -- never
        # blocks a run.
        try:
            from utils.provenance import collect_provenance

            manifest.data["provenance"] = collect_provenance()
        except Exception:
            manifest.data["provenance"] = {}

        return manifest
