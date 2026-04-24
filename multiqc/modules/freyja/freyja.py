import logging
from ast import literal_eval
from typing import Dict, Optional

from multiqc.base_module import BaseMultiqcModule, ModuleNoSamplesFound
from multiqc.plots import bargraph
from multiqc.utils import mqc_colour

log = logging.getLogger(__name__)


def _detect_pathogen_from_lineage(lineage_str: Optional[str]) -> str:
    """
    Detect pathogen type from lineage string.
    Returns: "SARS-CoV-2", "RSV-A", "RSV-B", or "Unknown"
    """
    if not lineage_str:
        return "Unknown"

    lineage_str = lineage_str.strip()
    if lineage_str.startswith("RSVa"):
        return "RSV-A"
    elif lineage_str.startswith("RSVb"):
        return "RSV-B"
    else:
        # Assume SARS-CoV-2 for other lineages
        return "SARS-CoV-2"


class MultiqcModule(BaseMultiqcModule):
    def __init__(self):
        super(MultiqcModule, self).__init__(
            name="Freyja",
            anchor="freyja",
            href="https://github.com/andersen-lab/Freyja",
            info="Recovers relative lineage abundances from mixed viral samples (SARS-CoV-2, RSV).",
            extra="""
            Freyja is a tool to recover relative lineage abundances from mixed viral samples from a
            sequencing dataset. It uses lineage-determining mutational "barcodes" derived from phylogenetic
            trees to solve the constrained (unit sum, non-negative) de-mixing problem. Supports SARS-CoV-2,
            RSVa, and RSVb.
            """,
            doi="10.1038/s41586-022-05049-6",
        )

        # To store the summary data and pathogen information
        data_by_sample: Dict[str, Dict] = dict()
        pathogen_by_sample: Dict[str, str] = dict()

        for f in self.find_log_files("freyja", filehandles=True):
            # Freyja has multiple summary files, but we only need to parse the one from the demix command.
            # More specifically, we only need the line that starts with "summarized".
            # ...
            # summarized	[('BQ.1*', 0.983), ('Omicron', 0.011), ('key', value)]
            # ...

            s_name: str = f["s_name"]

            # Read all lines to parse both summarized and lineages fields
            lines = list(f["f"])

            # Parse summarized line
            summarized_line = next((line for line in lines if line.startswith("summarized\t")), None)
            if not summarized_line:
                log.debug(f"No 'summarized' line found for '{s_name}', skipping sample")
                continue

            dict_str = summarized_line.split("\t")[1].strip()
            try:
                sample_dict: Dict[str, float] = dict(literal_eval(dict_str))
            except (ValueError, SyntaxError):
                log.error(f"Error parsing 'summarized' line for '{s_name}': {dict_str}, skipping sample")
                continue
            if not sample_dict:
                log.debug(f"No data in the 'summarized' line for '{s_name}': {dict_str}, skipping sample")
                continue

            # Parse lineages line to detect pathogen type
            lineages_line = next((line for line in lines if line.startswith("lineages\t")), None)
            if lineages_line:
                lineage_str = lineages_line.split("\t")[1].strip() if len(lineages_line.split("\t")) > 1 else None
            else:
                lineage_str = None
            pathogen = _detect_pathogen_from_lineage(lineage_str)

            if s_name in data_by_sample:
                log.debug(f"Duplicate sample name found! Overwriting: {s_name}")
            data_by_sample[s_name] = sample_dict
            pathogen_by_sample[s_name] = pathogen
            self.add_data_source(f, s_name)

        # Remove filtered samples
        data_by_sample = self.ignore_samples(data_by_sample)
        pathogen_by_sample = {s: p for s, p in pathogen_by_sample.items() if s in data_by_sample}

        # Let MultiQC know this module found no data
        if len(data_by_sample) == 0:
            raise ModuleNoSamplesFound

        log.info(f"Found {len(data_by_sample)} reports")

        # Superfluous function call to confirm that it is used in this module
        # Replace None with actual version if it is available
        self.add_software_version(None)

        self.write_data_file(data_by_sample, "multiqc_freyja")

        # sort data_by_sample to keep the reproducible order - as the files are discovered in a non-deterministic order
        data_by_sample = dict(sorted(data_by_sample.items()))

        # Group samples by pathogen
        samples_by_pathogen: Dict[str, Dict[str, Dict[str, float]]] = {}
        for s_name, sample_data in data_by_sample.items():
            pathogen = pathogen_by_sample.get(s_name, "Unknown")
            if pathogen not in samples_by_pathogen:
                samples_by_pathogen[pathogen] = {}
            samples_by_pathogen[pathogen][s_name] = sample_data

        # Collect top lineages and all lineages per pathogen
        top_lineages_by_pathogen: Dict[str, Dict[str, Dict]] = {}
        all_lineages_by_pathogen: Dict[str, set] = {}

        for pathogen, samples in samples_by_pathogen.items():
            top_lineages_dict = {}
            all_lineages = set()

            for s_name, sample_data in samples.items():
                top_lineage, top_lineage_value = max(sample_data.items(), key=lambda xv: xv[1])
                top_lineages_dict[s_name] = {
                    "top_lineage": top_lineage,
                    "top_lineage_percentage": top_lineage_value,
                }
                all_lineages.add(top_lineage)

            for s_name, sample_data in samples.items():
                for lineage in sample_data.keys():
                    if lineage not in all_lineages:
                        all_lineages.add(lineage)

            top_lineages_by_pathogen[pathogen] = top_lineages_dict
            all_lineages_by_pathogen[pathogen] = all_lineages

        self.scale = mqc_colour.mqc_colour_scale("plot_defaults")
        self.general_stats_cols(top_lineages_by_pathogen, all_lineages_by_pathogen)
        self.add_freyja_sections(samples_by_pathogen, all_lineages_by_pathogen)

    def general_stats_cols(self, top_lineages_by_pathogen: Dict[str, Dict], all_lineages_by_pathogen: Dict[str, set]):
        """Add columns displaying the most abundant lineage to the General Statistics table, grouped by pathogen"""

        # Process each pathogen separately
        for pathogen in sorted(top_lineages_by_pathogen.keys()):
            top_lineages_dict = top_lineages_by_pathogen[pathogen]
            all_lineages = all_lineages_by_pathogen[pathogen]

            # Create pathogen-specific column keys
            lineage_key = f"Top_lineage_freyja_{pathogen.replace('-', '_')}"
            percentage_key = f"Top_lineage_freyja_percentage_{pathogen.replace('-', '_')}"

            # Transform data to use pathogen-specific keys
            transformed_data = {}
            for s_name, data in top_lineages_dict.items():
                transformed_data[s_name] = {
                    lineage_key: data["top_lineage"],
                    percentage_key: data["top_lineage_percentage"],
                }

            headers = {
                lineage_key: {
                    "title": f"Top lineage ({pathogen})",
                    "description": f"The most abundant {pathogen} lineage in the sample",
                    "bgcols": {x: self.scale.get_colour(i) for i, x in enumerate(all_lineages)},
                },
                percentage_key: {
                    "title": f"Top lineage % ({pathogen})",
                    "description": f"The percentage of the most abundant {pathogen} lineage in the sample",
                    "max": 100,
                    "min": 0,
                    "scale": "Blues",
                    "modify": lambda x: x * 100,
                    "suffix": "%",
                },
            }

            self.general_stats_addcols(transformed_data, headers)

    def add_freyja_sections(self, samples_by_pathogen: Dict[str, Dict], all_lineages_by_pathogen: Dict[str, set]):
        """Add separate sections for each pathogen"""

        for pathogen in sorted(samples_by_pathogen.keys()):
            data_by_sample = samples_by_pathogen[pathogen]
            lineages = all_lineages_by_pathogen[pathogen]

            pconfig = {
                "id": f"Freyja_plot_{pathogen.replace('-', '_')}",
                "title": f"Freyja: Top lineages ({pathogen})",
                "ylab": "relative abundance",
                "y_clipmax": 1,
                "cpswitch": False,
                "cpswitch_c_active": False,
            }
            cats = {x: {"name": x, "color": self.scale.get_colour(i, lighten=1)} for i, x in enumerate(lineages)}

            # Customize description based on pathogen
            if pathogen == "SARS-CoV-2":
                description = """
                    Relative lineage abundances from mixed SARS-CoV-2 samples. Hover over the column headers for descriptions and click _Help_ for more in-depth documentation.
                    """
                helptext = """
                    The graph denotes a sum of all lineage abundances in a particular WHO designation, otherwise they are grouped into "Other".
                    Lineages abundances are calculated as the number of reads that are assigned to a particular lineage.
                    Lineages and their corresponding abundances are summarized by constellation.

                    > **Note**: Lineage designation is based on the used WHO nomenclature, which could vary over time.
                    """
            else:
                description = f"""
                    Relative lineage abundances from {pathogen} samples. Hover over the column headers for descriptions and click _Help_ for more in-depth documentation.
                    """
                helptext = f"""
                    The graph shows relative abundances of {pathogen} lineages detected in each sample.
                    Lineages abundances are calculated as the number of reads that are assigned to a particular lineage.
                    """

            self.add_section(
                name=f"Freyja Summary ({pathogen})",
                anchor=f"freyja-summary-{pathogen.lower().replace('-', '_')}",
                description=description,
                helptext=helptext,
                plot=bargraph.plot(data_by_sample, cats, pconfig),
            )
