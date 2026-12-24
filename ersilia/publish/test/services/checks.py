import csv
from contextlib import ExitStack
import json
import math
import numpy as np
import os
import random
import shutil
from pathlib import Path
from typing import Any

# ruff: noqa
MISSING_PACKAGES = False
try:
    from fuzzywuzzy import fuzz
    from scipy.stats import spearmanr
except ImportError:
    MISSING_PACKAGES = True
# ruff: enable
from .constants import Checks, Options, STATUS_CONFIGS, PREDEFINED_COLUMN_FILE
from ....default import NO_INPUT_PROCESSED_EXIT_CODE
from .io import IOService
from ....utils.exceptions_utils import test_exceptions as texc
from ....utils.hdf5 import Hdf5DataLoader
from ....store.utils import echo_exceptions, ClickInterface
from ....hub.content.base_information_validator import BaseInformationValidator
from ....hub.content.columns_information import ColumnsInformation

class CheckService:
    """
    Service for performing various checks on the model.

    Parameters
    ----------
    logger : logging.Logger
        Logger for logging messages.
    model_id : str
        Identifier of the model.
    dir : str
        Directory where the model repository is located.
    from_github : bool
        Flag indicating whether to fetch the repository from GitHub.
    from_dockerhub : bool
        Flag indicating whether to fetch the repository from DockerHub.
    ios : IOService
        Instance of IOService for handling input/output operations.

    Examples
    --------
    .. code-block:: python

        check_service = CheckService(
            logger=logger,
            model_id="model_id",
            dir="/path/to/dir",
            from_github=True,
            from_dockerhub=False,
            ios=ios,
        )
        check_service.check_files()
    """

    def __init__(
        self,
        logger: Any,
        model_id: str,
        dir: str,
        from_github: bool,
        from_dockerhub: bool,
        ios: IOService,
    ):
        self.logger = logger
        self.model_id = model_id
        self.dir = dir
        self.from_github = from_github
        self.from_dockerhub = from_dockerhub
        self.ios = ios
        self._run_check = self.ios._run_check
        self._read_metadata = self.ios._read_metadata
        self._generate_table = self.ios._generate_table
        self.get_file_requirements = self.ios.get_file_requirements
        self.console = ios.console
        self.original_data_list = []
        self.check_results = ios.check_results

    def _get_output_consistency(self):
        if self.dir is not None:
            output_consistency = self.ios.get_output_consistency()
        else:
            output_consistency = "Fixed"
        return output_consistency

    def _check_file_existence(self, path):
        if not os.path.exists(os.path.join(self.dir, path)):
            raise FileNotFoundError(f"File '{path}' does not exist.")

    def check_files(self):
        """
        Check the existence of required files for the model.
        """
        requirements = self.get_file_requirements()
        for file in requirements:
            self.logger.debug(f"Checking file: {file}")
            self._run_check(self._check_file_existence, None, f"{file}", file)

    def _check_model_id(self, data):
        self.logger.debug("Checking model ID...")
        if data["Identifier"] != self.model_id:
            raise texc.WrongCardIdentifierError(self.model_id)

    def _check_model_slug(self, data):
        key = "Slug"
        self.logger.debug(f"Checking {key} field..")

        if key not in data:
            raise texc.EmptyKey(key)

        if not data[key]:
            raise texc.EmptyField(key)

        if not BaseInformationValidator().validate_slug(data[key]):
            raise texc.InvalidEntry(
                key,
                "A slug must be 1-4 lowercase words separated by hyphens, at most 60 characters.",
            )

    def _check_model_description(self, data):
        self.logger.debug("Checking model description...")

        if not BaseInformationValidator().validate_description(data["Description"]):
            raise texc.EmptyField("Description")

        if not data["Description"]:
            raise texc.EmptyField("Description")

    def _check_model_tag(self, data):
        self.logger.debug("Checking model tag...")

        if not BaseInformationValidator().validate_tag(data["Tag"]):
            raise texc.EmptyField("Tag")

        if not data["Tag"]:
            raise texc.EmptyField("Tag")

    def _check_model_license(self, data):
        self.logger.debug("Checking model license...")

        if not data["License"]:
            raise texc.EmptyField("License")

        if not BaseInformationValidator().validate_license(data["License"]):
            raise texc.EmptyField("License")

    def _check_model_source_code(self, data):
        self.logger.debug("Checking model source code...")
        key = "Source Code"
        if not BaseInformationValidator().validate_source_code(data[key]):
            raise texc.EmptyField(key)

        if not data[key]:
            raise texc.EmptyField(key)

    def _check_model_source_title(self, data):
        key = "Title"
        self.logger.debug(f"Checking {key} field..")

        if key not in data:
            raise texc.EmptyKey(key)

        if not data[key]:
            raise texc.EmptyField(key)

        if not BaseInformationValidator().validate_title(data[key]):
            raise texc.InvalidEntry(key)

    def _check_model_status(self, data):
        self.logger.debug("Checking model status...")
        key = "Status"

        if not BaseInformationValidator().validate_status(data[key]):
            raise texc.EmptyField(key)

        if not data["Status"]:
            raise texc.EmptyField("Status")

    def _check_model_contributor(self, data):
        key = "Contributor"
        self.logger.debug(f"Checking {key} field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)
        else:
            raise texc.EmptyKey(key)

        if not BaseInformationValidator().validate_contributor(data[key]):
            raise texc.EmptyField(key)

    def _check_model_interpret(self, data):
        self.logger.debug("Checking model interpretation...")
        key = "Interpretation"
        if not data[key]:
            raise texc.EmptyField(key)

        if not BaseInformationValidator().validate_interpretation(data[key]):
            raise texc.EmptyField(key)

    def _check_model_dockerhub_url(self, data):
        key = "DockerHub"
        self.logger.debug(f"Checking {key} URL field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)
        else:
            raise texc.EmptyKey(key)

        if not BaseInformationValidator().validate_dockerhub(data[key]):
            raise texc.EmptyField(key)

    def _check_model_s3_url(self, data):
        key = "S3"
        self.logger.debug(f"Checking {key} URL field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)
        else:
            raise texc.EmptyKey(key)

        if not BaseInformationValidator().validate_s3(data[key]):
            raise texc.EmptyField(key)

    def _check_model_arch(self, data):
        key = "Docker Architecture"
        self.logger.debug(f"Checking {key} field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)
        else:
            raise texc.EmptyKey(key)

        if not BaseInformationValidator().validate_docker_architecture(data[key]):
            raise texc.EmptyField(key)

    def _check_model_publication(self, data):
        key = "Publication"
        self.logger.debug(f"Checking {key} field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)

        if not BaseInformationValidator().validate_publication(data[key]):
            raise texc.EmptyField(key)

        if data.get("Publication Type") == "Peer reviewed":
            if not BaseInformationValidator().is_valid_doi(data[key]):
                raise texc.InvalidEntry(key)

    def _check_model_task(self, data):
        self.logger.debug("Checking model task...")
        key = "Task"

        if not BaseInformationValidator().validate_task(data[key]):
            raise texc.EmptyField(key)

    def _check_model_output(self, data):
        self.logger.debug("Checking model output...")
        key = "Output"
        if not BaseInformationValidator().validate_output(data[key]):
            raise texc.EmptyField(key)

        self.logger.debug("All outputs are valid.")

    def _check_model_input(self, data):
        self.logger.debug("Checking model input")
        key = "Input"
        if not BaseInformationValidator().validate_input(data[key]):
            raise texc.EmptyField(key)

        self.logger.debug("All Inputs are valid.")

    def _check_model_output_type(self, data):
        self.logger.debug("Checking model output type...")
        valid_output_types = ["String", "Float", "Integer"]

        model_output_type = data.get("Output Type")
        model_output_type = (
            model_output_type[0]
            if isinstance(model_output_type, list)
            else model_output_type
        )
        if not model_output_type or model_output_type not in valid_output_types:
            raise texc.InvalidEntry("Output Type")

    # NEW FILEDS:

    def _check_model_source(self, data):
        key = "Source"
        self.logger.debug(f"Checking {key}  field..")

        if not BaseInformationValidator().validate_source(data[key]):
            raise texc.EmptyField(key)

        if not data[key]:
            raise texc.EmptyField(key)

    def _check_model_source_type(self, data):
        key = "Source Type"

        if not BaseInformationValidator().validate_source_type(data[key]):
            raise texc.EmptyField(key)

        self.logger.debug(f"Checking {key}  field..")
        if not data[key]:
            raise texc.EmptyField(key)

    def _check_model_sub_tasks(self, data):
        key = "Subtask"

        if not BaseInformationValidator().validate_subtask(data[key]):
            raise texc.EmptyField(key)

        self.logger.debug(f"Checking {key}  field..")
        if not data[key]:
            raise texc.EmptyField(key)

    def _check_model_input_dim(self, data):
        key = "Input Dimension"

        if not BaseInformationValidator().validate_input_dimension(data[key]):
            raise texc.EmptyField(key)

        self.logger.debug(f"Checking {key}  field..")
        if not data[key]:
            raise texc.EmptyField(key)

    def _check_model_target_organism(self, data):
        key = "Target Organism"

        if not BaseInformationValidator().validate_target_organism(data[key]):
            raise texc.EmptyField(key)

        self.logger.debug(f"Checking {key}  field..")
        if not data[key]:
            raise texc.EmptyField(key)

    def _check_model_biomedical_area(self, data):
        key = "Biomedical Area"

        if not BaseInformationValidator().validate_biomedical_area(data[key]):
            raise texc.EmptyField(key)

        self.logger.debug(f"Checking {key}  field..")
        if not data[key]:
            raise texc.EmptyField(key)

    def _check_model_output_dim(self, data):
        key = "Output Dimension"
        self.logger.debug(f"Checking {key}  field..")

        if not BaseInformationValidator().validate_output_dimension(data[key]):
            raise texc.EmptyField(key)

        if not data[key]:
            raise texc.EmptyField(key)
        
    def _check_model_output_consistency(self, data):
        key = "Output Consistency"

        if not BaseInformationValidator().validate_output_consistency(data[key]):
            raise texc.EmptyField(key)

        self.logger.debug(f"Checking {key}  field..")
        if not data[key]:
            raise texc.EmptyField(key)

    def _check_model_contribution_date(self, data):
        key = "Incorporation Date"

        self.logger.debug(f"Checking {key}  field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)
        else:
            raise texc.EmptyKey(key)

        if not BaseInformationValidator().validate_incorporation_date(data[key]):
            raise texc.EmptyField(key)

    def _check_model_image_size(self, data):
        key = "Image Size"

        self.logger.debug(f"Checking {key}  field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)
        else:
            raise texc.EmptyKey(key)

        if not BaseInformationValidator().is_numeric(data[key]):
            raise texc.EmptyField(key)

    def _check_model_env_size(self, data):
        key = "Environment Size"

        self.logger.debug(f"Checking {key}  field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)
        else:
            raise texc.EmptyKey(key)

        if not BaseInformationValidator().is_numeric(data[key]):
            raise texc.EmptyField(key)

    def _last_packaging_date(self, data):
        key = "Last Packaging Date"
        self.logger.debug(f"Checking {key}  field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)
        else:
            raise texc.EmptyKey(key)

    def _check_model_model_size(self, data):
        key = "Model Size"

        self.logger.debug(f"Checking {key}  field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)
        else:
            raise texc.EmptyKey(key)

        if not BaseInformationValidator().is_numeric(data[key]):
            raise texc.EmptyField(key)

    def _check_model_computational_performance_one(self, data):
        key = "Computational Performance 1"

        self.logger.debug(f"Checking {key}  field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)
        else:
            raise texc.EmptyKey(key)

        if not BaseInformationValidator().is_numeric(data[key]):
            raise texc.EmptyField(key)

    def _check_model_computational_performance_two(self, data):
        key = "Computational Performance 2"

        self.logger.debug(f"Checking {key}  field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)
        else:
            raise texc.EmptyKey(key)

        if not BaseInformationValidator().is_numeric(data[key]):
            raise texc.EmptyField(key)

    def _check_model_computational_performance_three(self, data):
        key = "Computational Performance 3"

        self.logger.debug(f"Checking {key}  field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)
        else:
            raise texc.EmptyKey(key)

        if not BaseInformationValidator().is_numeric(data[key]):
            raise texc.EmptyField(key)

    def _check_model_computational_performance_four(self, data):
        key = "Computational Performance 4"

        self.logger.debug(f"Checking {key}  field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)
        else:
            raise texc.EmptyKey(key)

        if not BaseInformationValidator().is_numeric(data[key]):
            raise texc.EmptyField(key)

    def _check_model_computational_performance_five(self, data):
        key = "Computational Performance 5"

        self.logger.debug(f"Checking {key}  field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)
        else:
            raise texc.EmptyKey(key)

        if not BaseInformationValidator().is_numeric(data[key]):
            raise texc.EmptyField(key)

    def _check_model_release(self, data):
        key = "Release"

        self.logger.debug(f"Checking {key}  field..")
        if key in data:
            if not data[key]:
                raise texc.EmptyField(key)
        else:
            raise texc.EmptyKey(key)

        if not BaseInformationValidator().is_semver(data[key]):
            raise texc.EmptyField(key)

    def check_information(self):
        """
        Perform various checks on the model information.

        Parameters
        ----------
        output : file-like object
            The output file to write to.
        """
        self.logger.debug(f"Beginning checks for {self.model_id} model information")
        data = self._read_metadata()

        self._run_check(self._check_model_id, data, "Model ID")
        self._run_check(self._check_model_slug, data, "Model Slug")
        self._run_check(self._check_model_status, data, "Model Status")
        self._run_check(self._check_model_source_title, data, "Model Title")
        self._run_check(self._check_model_description, data, "Model Description")
        self._run_check(self._check_model_task, data, "Model Task")
        self._run_check(self._check_model_input, data, "Model Input")
        self._run_check(self._check_model_output, data, "Model Output")
        self._run_check(self._check_model_interpret, data, "Model Interpretation")
        self._run_check(self._check_model_tag, data, "Model Tag")
        self._run_check(self._check_model_license, data, "Model License")
        self._run_check(self._check_model_publication, data, "Model Publication")
        self._run_check(self._check_model_source_code, data, "Model Source Code")
        self._run_check(self._check_model_contributor, data, "Model Contributor")
        self._run_check(self._check_model_dockerhub_url, data, "Model Dockerhub URL")
        self._run_check(self._check_model_s3_url, data, "Model S3 URL")
        self._run_check(self._check_model_arch, data, "Model Docker Architecture")
        # New added fields
        self._run_check(self._check_model_biomedical_area, data, "Model Biomodel Area")
        self._run_check(
            self._check_model_target_organism, data, "Model Target Organism"
        )
        self._run_check(self._check_model_source, data, "Model Source")
        self._run_check(self._check_model_source_type, data, "Model Source Type")
        self._run_check(self._check_model_sub_tasks, data, "Model Sub Tasks")
        self._run_check(self._check_model_input_dim, data, "Model Input Dimensions")
        self._run_check(self._check_model_output_dim, data, "Model Output Dimension")
        self._run_check(
            self._check_model_output_consistency, data, "Model Output Consistency"
        )
        self._run_check(
            self._check_model_contribution_date, data, "Model Contribution Date"
        )
        self._run_check(self._check_model_image_size, data, "Model Image Size")
        self._run_check(self._check_model_env_size, data, "Model Environment Size")
        self._run_check(self._check_model_model_size, data, "Model Directory Size")
        self._run_check(self._last_packaging_date, data, "Last Packaging Date")
        self._run_check(
            self._check_model_computational_performance_one,
            data,
            "Model Computational Performance for 1 input",
        )
        self._run_check(
            self._check_model_computational_performance_two,
            data,
            "Model Computational Performance for 10 input",
        )
        self._run_check(
            self._check_model_computational_performance_three,
            data,
            "Model Computational Performance for 100 input",
        )
        self._run_check(
            self._check_model_computational_performance_four,
            data,
            "Model Computational Performance for 1000 input",
        )
        self._run_check(
            self._check_model_computational_performance_five,
            data,
            "Model Computational Performance for 10000 input",
        )
        self._run_check(
            self._check_model_release,
            data,
            "Model Release Version",
        )

    def _duplicate(self, csv_file):
        with open(csv_file, mode="r", newline="", encoding="utf-8") as file:
            reader = list(csv.DictReader(file))
            if not reader:
                return

            sr = random.choice(reader)
            duplicates = [sr.copy() for _ in range(Options.NUM_SAMPLES.value)]
        with open(csv_file, mode="a", newline="", encoding="utf-8") as file:
            writer = csv.DictWriter(file, fieldnames=reader[0].keys())
            writer.writerows(duplicates)

    def check_dim(self):
        odm, odc = self.ios.get_model_dim()
        if odm == odc:
            return (
                f"Metadata dim and run column file dim check",
                "Dimensions are equal",
                str(STATUS_CONFIGS.PASSED),
            )
        return (
            f"Metadata dim and run column file dim check",
            "Dimensions are not equal",
            str(STATUS_CONFIGS.FAILED),
        )

    def get_inputs(self, types):
        samples = IOService._get_input_from_example_file(self.dir)
        if types == "str":
            return samples[0]
        if types == "list":
            return json.dumps(samples)
        if types == "csv":
            return IOService._get_input_file_path(self.dir)

    def _is_invalid_value(self, value):
        try:
            if value is None:
                return True
            if isinstance(value, str):
                if value.strip().lower() in {"", "nan", "null", "none"}:
                    return True
            if isinstance(value, float) and (np.isnan(value) or np.isinf(value)):
                return True

            if isinstance(value, (list, tuple)):
                return any(self._is_invalid_value(item) for item in value)
            if isinstance(value, dict):
                return any(self._is_invalid_value(item) for item in value.values())
            if isinstance(value, (np.ndarray)):
                return np.any(np.isnan(value)) or np.any(np.isinf(value))
        except Exception:
            return True
        return False

    def trim_string(self, text, max_length=100):
        if len(text) <= max_length:
            return text
        return (
            text[:max_length].rsplit(" ", 1)[0] + "..."
            if " " in text[:max_length]
            else text[:max_length] + "..."
        )

    def _input_matchs_output_order(self, input_data, output_data):
        return input_data == output_data

    def _check_csv(self, file_path, input_type="list"):
        self.logger.debug(f"Checking CSV file: {file_path} for {input_type} input")
        error_details = []
        is_online = False
        is_fixed = False

        metadata = {}
        try:
            metadata = self.ios._read_metadata()
        except:
            self.logger.info("Models are running from playground!")
            metadata["Source"] = "Local"

        if "Source" in metadata:
            if metadata["Source"] == "Online":
                is_online = True
        if "Output Consistency" in metadata:
            if metadata["Output Consistency"] == "Fixed":
                is_fixed = True
        try:
            with open(file_path, "r") as f:
                reader = csv.DictReader(f)
                rows = list(reader)
                output_data = [row.get("input") or row.get("smiles") for row in rows]
                is_order_matchs = self._input_matchs_output_order(
                    self.original_data_list, output_data
                )
                if not is_order_matchs:
                    error_details.append("Inputs and outputs order does not match!")
            if is_fixed:
                missing_values_in_first_col = self.find_missing_first_output_col(
                    file_path
                )
                if not is_online:
                    if len(missing_values_in_first_col) > 0:
                        error_details.extend(missing_values_in_first_col)
                else:
                    if len(missing_values_in_first_col) == len(rows):
                        error_details.extend(missing_values_in_first_col)

            else:
                status = self._check_all_columns_not_null(file_path)
                if status[0][-1] == str(STATUS_CONFIGS.FAILED):
                    error_details.append(
                        f"All outputs are None. Invalid output content. {status[0][1]}"
                    )

            if error_details:
                return (
                    f"{input_type.upper()}-CSV",
                    f"Validation failed: {', '.join(error_details)}",
                    str(STATUS_CONFIGS.FAILED),
                )
            return (
                f"{input_type.upper()}-CSV",
                "Valid Content and Input Match",
                str(STATUS_CONFIGS.PASSED),
            )
        except Exception as e:
            return (
                f"{input_type.upper()}-CSV",
                f"Validation error: {str(e)}",
                str(STATUS_CONFIGS.FAILED),
            )

    def _get_original_data_list(self, inp_type, inp_data):
        if inp_type == "str":
            return [inp_data]
        elif inp_type == "list":
            return json.loads(inp_data)
        elif inp_type == "csv":
            with open(inp_data, "r") as f:
                reader = csv.DictReader(f)
                data_list = []
                for row in reader:
                    # A file can hold both columns; take one value per row, so
                    # the list stays comparable with the model's output rows.
                    for key in ("input", "smiles"):
                        if key in row:
                            data_list.append(row[key])
                            break
                return data_list
        else:
            raise ValueError(f"Unsupported input type: {inp_type}")

    def check_model_output_content(self, run_example, run_model, reuse_output=None):
        """
        Run the model on the example input and validate the output files.

        Parameters
        ----------
        run_example : callable
            Not used.
        run_model : callable
            run_model(inputs, output, batch) -> result
        reuse_output : str, optional
            A CSV output already produced for the example CSV input (by
            'ersilia fetch'). It is validated instead of running the model
            again for the CSV-to-CSV case; other cases still run the model.
        """
        status = []
        self.logger.debug("Checking model output...")
        for inp_type in Options.INPUT_TYPES_TEST.value:
            for output_file in Options.OUTPUT_FILES_TEST.value:
                inp_data = self.get_inputs(inp_type)
                self.original_data_list = self._get_original_data_list(
                    inp_type, inp_data
                )
                if reuse_output and inp_type == "csv" and output_file.endswith(".csv"):
                    self.logger.info(
                        f"Reusing the example output from fetch instead of running the model again: {reuse_output}"
                    )
                    shutil.copyfile(reuse_output, output_file)
                else:
                    run_model(inputs=inp_data, output=output_file, batch=100)
                self.logger.info("validating output")
                _status = self.validate_file_content(output_file, inp_type)
                status.append(_status)
        return status

    def validate_file_content(self, file_path, input_type):
        """
        Validate output file content and check input data match.
        """

        def check_json():
            self.logger.debug(
                f"Checking JSON file: {file_path} for input: {input_type}"
            )
            error_details = []
            try:
                with open(file_path, "r") as f:
                    content = json.load(f)

                def _validate_item(item, path="result"):
                    if self._is_invalid_value(item):
                        self.logger.error(f"Invalid value at {path}: {item}")
                        error_details.append(f"Invalid value at {path}: {item}")
                    elif isinstance(item, dict):
                        for key, value in item.items():
                            _validate_item(value, f"{path}.{key}")
                    elif isinstance(item, list):
                        for idx, val in enumerate(item):
                            _validate_item(val, f"{path}[{idx}]")

                _validate_item(content)

                try:
                    output_data = []
                    for item in content:
                        if "input" in item and isinstance(item["input"], dict):
                            output_data.append(item["input"].get("input", None))
                        else:
                            error_details.append(
                                "Missing 'input' structure in JSON item"
                            )
                            break

                    self.logger.info(
                        f"Matching the input data in JSON file: {output_data} and original data: {self.original_data_list}"
                    )

                    total_outputs = len(output_data)
                    null_count = sum(1 for data in output_data if data is None)
                    null_percentage = (
                        (null_count / total_outputs) if total_outputs > 0 else 0
                    )

                    if self._get_output_consistency() != "Fixed":
                        if null_percentage > 0.99:
                            error_details.append(
                                "Null output percentage exceeds 25% for variable output consistency."
                            )

                        non_null_output = [s for s in output_data if s is not None]
                        non_null_expected = [
                            s for s in self.original_data_list if s is not None
                        ]
                        if non_null_output != non_null_expected:
                            error_details.append(
                                "Non-null input data mismatch or order incorrect in JSON."
                            )
                    else:
                        if null_count > 0:
                            error_details.append(
                                "Null outputs found in fixed output consistency."
                            )
                        elif output_data != self.original_data_list:
                            error_details.append(
                                "Input data mismatch or order incorrect in JSON."
                            )
                except Exception as e:
                    error_details.append(f"Error checking data in JSON: {str(e)}")

                if error_details:
                    return (
                        f"{input_type.upper()}-JSON",
                        f"Validation failed: {', '.join(error_details)}",
                        str(STATUS_CONFIGS.FAILED),
                    )
                return (
                    f"{input_type.upper()}-JSON",
                    "Valid Content and Input Match",
                    str(STATUS_CONFIGS.PASSED),
                )
            except Exception as e:
                return (
                    f"{input_type.upper()}-JSON",
                    f"Validation error: {str(e)}",
                    str(STATUS_CONFIGS.FAILED),
                )

        def check_h5():
            self.logger.debug(f"Checking HDF5 file: {file_path}")
            error_details = []
            metadata = {}
            try:
                metadata = self.ios._read_metadata()
            except:
                self.logger.info("Models are running from playground!")
                metadata["Source"] = "Local"

            is_online = False
            if "Source" in metadata:
                if metadata["Source"] == "Online":
                    is_online = True
            is_fixed = False
            if "Output Consistency" in metadata:
                if metadata["Output Consistency"] == "Fixed":
                    is_fixed = True
            if is_fixed and is_online:
                return (
                    f"{input_type.upper()}-HDF5",
                    f"Test not applicable for online models with fixed output consistency",
                    str(STATUS_CONFIGS.WARNING),
                )

            try:
                loader = Hdf5DataLoader()
                loader.load(file_path)

                content = next(
                    (
                        x
                        for x in [
                            loader.values,
                            loader.keys,
                            loader.inputs,
                            loader.features,
                        ]
                        if x is not None
                    ),
                    None,
                )

                output_data = (
                    [s for s in loader.inputs] if loader.inputs is not None else []
                )
                is_order_matchs = self._input_matchs_output_order(
                    self.original_data_list, output_data
                )

                if not is_order_matchs:
                    error_details.append("Order Mis match happens")

                if content is None or (hasattr(content, "size") and content.size == 0):
                    error_details.append("Empty content")

                content_array = np.array(content)

                if np.issubdtype(content_array.dtype, np.floating):
                    invalid_mask = np.isnan(content_array)
                elif np.issubdtype(content_array.dtype, np.integer):
                    invalid_mask = np.full(content_array.shape, False)
                elif content_array.dtype.kind in ["S", "U"]:
                    invalid_mask = content_array == ""
                elif content_array.dtype.kind == "O":

                    def is_empty(x):
                        if isinstance(x, bytes):
                            return x == b""
                        elif isinstance(x, str):
                            return x == ""
                        else:
                            return False

                    vector_is_empty = np.vectorize(is_empty)
                    invalid_mask = vector_is_empty(content_array)
                else:
                    invalid_mask = np.full(content_array.shape, False)

                if invalid_mask.any():
                    invalid_indices = np.argwhere(invalid_mask)
                    error = "H5 content invalid value at index: " + ", ".join(
                        str(index) for index in invalid_indices
                    )
                    error = self.trim_string(error)
                    self.logger.error(error)
                    error_details.append(error)

                if error_details:
                    return (
                        f"{input_type.upper()}-HDF5",
                        error_details,
                        str(STATUS_CONFIGS.FAILED),
                    )

                return (
                    f"{input_type.upper()}-HDF5",
                    "Valid content and Input Match"
                    if not error_details
                    else f"Errors: {', '.join(error_details)}",
                    str(
                        (STATUS_CONFIGS.PASSED)
                        if not error_details
                        else STATUS_CONFIGS.FAILED
                    ),
                )

            except Exception as e:
                return (
                    f"{input_type.upper()}-HDF5",
                    f"Validation error: {str(e)}",
                    str(STATUS_CONFIGS.FAILED),
                )

        if not Path(file_path).exists():
            raise FileNotFoundError(f"File {file_path} not found.")

        file_ext = Path(file_path).suffix.lower()
        if file_ext == ".json":
            return check_json()
        elif file_ext == ".h5":
            return check_h5()
        elif file_ext == ".csv":
            return self._check_csv(file_path, input_type)
        else:
            raise ValueError(f"Unsupported file type: {file_ext}")

    def _read_column_header(self, reader):
        return [row[0] for row in reader if row][1:]

    def _find_csv_mismatches(self, csv_out_one, csv_out_two):
        is_online = False
        metadata = {}
        try:
            metadata = self.ios._read_metadata()
        except:
            self.logger.info("Models are running from playground!")
            metadata["Source"] = "Local"
        if "Source" in metadata:
            if metadata["Source"] == "Online":
                is_online = True

        with open(csv_out_one) as f:
            reader = csv.reader(f)
            header = next(reader)
            idxs = [
                i for i, col in enumerate(header) if col != "input" and col != "key"
            ]
            rows1 = []
            for r in reader:
                if len(r) != len(header):
                    raise Exception("There was a row with less columns than expected")
                rows1.append([r[i] for i in idxs])
        with open(csv_out_two) as f:
            reader = csv.reader(f)
            header = next(reader)
            idxs = [
                i for i, col in enumerate(header) if col != "input" and col != "key"
            ]
            rows2 = []
            for r in reader:
                if len(r) != len(header):
                    return [
                        (
                            Checks.COLUMN_MISMATCH,
                            "There was a row with less columns than expected",
                            str(STATUS_CONFIGS.FAILED),
                        )
                    ]
                rows2.append([r[i] for i in idxs])
        mismatches = []
        max_rows = max(len(rows1), len(rows2))
        for i in range(max_rows):
            row1 = rows1[i] if i < len(rows1) else []
            row2 = rows2[i] if i < len(rows2) else []
            max_cols = max(len(row1), len(row2))
            is_empty_row1 = True
            is_empty_row2 = True
            for x in row1:
                if x:
                    is_empty_row1 = False
                    break
            for x in row2:
                if x:
                    is_empty_row2 = False
                    break
            if is_empty_row1 or is_empty_row2:
                if is_online:
                    continue
            for j in range(max_cols):
                v1 = row1[j] if j < len(row1) else None
                v2 = row2[j] if j < len(row2) else None

                try:
                    if v1 == "" or v2 == "":
                        raise ValueError

                    f1 = float(v1)
                    f2 = float(v2)

                    if math.isnan(f1) and math.isnan(f2):
                        continue

                    if abs(f1 - f2) > 0.1:
                        mismatches.append((i, j, v1, v2))

                except (ValueError, TypeError):
                    if v1 != v2:
                        mismatches.append((i, j, v1, v2))

        half_cut = len(rows1[0]) // 2 if rows1 else 0
        if mismatches:
            if len(mismatches) >= half_cut:
                return [
                    (
                        Checks.COLUMN_MISMATCH,
                        f"Column mismatches found (and more): {mismatches[:3]}",
                        str(STATUS_CONFIGS.FAILED),
                    )
                ]
        return [
            (Checks.COLUMN_MISMATCH, "No column mismatches", str(STATUS_CONFIGS.PASSED))
        ]

    def find_missing_first_output_col(self, path):
        missing = []
        with open(path, newline="") as f:
            reader = csv.reader(f)
            next(reader, None)
            for i, row in enumerate(reader):
                if len(row) <= 2:
                    missing.append((i, 3))
                    continue
                val = row[2]
                if self._is_invalid_value(val):
                    missing.append((i, 3))
        return missing

    def _check_all_columns_not_null(self, path):
        col_index = 2
        missing_rows = []
        total_rows = 0
        with open(path, newline="", encoding="utf-8") as f:
            reader = csv.reader(f)
            header = next(reader, []) or []
            missing_cols = []
            for row in reader:
                total_rows += 1
                vals = row[col_index:]
                num_missing = 0
                for val in vals:
                    if self._is_invalid_value(val):
                        num_missing += 1
                missing_cols += [num_missing]
            # The header gives the column count, so a file with no data rows
            # does not raise and does not depend on the last row read.
            total_cols = len(header) - col_index

        if total_rows == 0:
            return [
                (
                    Checks.EMPTY_COLUMNS,
                    "No output rows to check",
                    str(STATUS_CONFIGS.FAILED),
                )
            ]

        fully_empty_rows = [
            i for i, val in enumerate(missing_cols) if val == total_cols
        ]

        partially_empty_rows = [
            i for i, val in enumerate(missing_cols) if val > 0 and val < total_cols
        ]

        if len(fully_empty_rows) == total_rows:
            return [
                (
                    Checks.EMPTY_COLUMNS,
                    "All columns values are nulls",
                    str(STATUS_CONFIGS.FAILED),
                )
            ]

        if len(fully_empty_rows) > 0:
            missing_rows += fully_empty_rows
            return [
                (
                    Checks.EMPTY_COLUMNS,
                    f"All columns values are nulls at these row indices: {missing_rows}",
                    str(STATUS_CONFIGS.WARNING),
                )
            ]

        if len(partially_empty_rows) > 0:
            missing_rows += partially_empty_rows
            return [
                (
                    Checks.EMPTY_COLUMNS,
                    f"Some columns values are nulls at these row indices: {missing_rows}",
                    str(STATUS_CONFIGS.WARNING),
                )
            ]

        return [
            (
                Checks.EMPTY_COLUMNS,
                "All columns values are not nulls",
                str(STATUS_CONFIGS.PASSED),
            )
        ]

    def check_model_columns_name(self):
        column_names= self.ios.get_model_run_columns()
        if not column_names:
            return (
                f"Column names validation check",
                "No column names found in the model run file",
                str(STATUS_CONFIGS.FAILED),
            )
        
        for d in column_names:
            if d.islower() is False or not d.replace("_", "").isalnum():
                return (
                    f"Column names validation check",
                    "Column names are not valid: must be lowercase and alphanumeric with underscores",
                    str(STATUS_CONFIGS.FAILED),
                )
           
        return (
            f"Column names validation check",
            "Column names are valid",
            str(STATUS_CONFIGS.PASSED),
        )

        
    def compare_csv_columns(self, column_csv, csv_file):
        try:
            with ExitStack() as stack:
                f1 = stack.enter_context(open(column_csv, "r", newline=""))
                f2 = stack.enter_context(open(csv_file, "r", newline=""))
                reader1 = csv.reader(f1)
                reader2 = csv.reader(f2)

                first_column_values = self._read_column_header(reader1)
                header2 = next(reader2, None)
                header2 = header2 if "framework/examples" in csv_file else header2[2:]

                if not first_column_values or header2 is None:
                    return [
                        (
                            Checks.COLUMN_NAME_VALIDITY.value,
                            Checks.COLUMN_CHECK_FAILURE.value,
                            str(STATUS_CONFIGS.FAILED),
                        )
                    ]

                if first_column_values == header2:
                    return [
                        (
                            Checks.COLUMN_NAME_VALIDITY.value,
                            Checks.COLUMN_CHECK_SUCCESS.value,
                            str(STATUS_CONFIGS.PASSED),
                        )
                    ]
                else:
                    return [
                        (
                            Checks.COLUMN_NAME_VALIDITY.value,
                            Checks.COLUMN_CHECK_FAILURE.value,
                            str(STATUS_CONFIGS.FAILED),
                        )
                    ]

        except Exception as e:
            return [
                (
                    Checks.COLUMN_NAME_VALIDITY.value,
                    f"An error occurred: {e}",
                    str(STATUS_CONFIGS.FAILED),
                )
            ]

    def _results_are_valid(self, results):
        if not results:
            return False
        if isinstance(results, dict):
            return any(v is not None for v in results.values())
        elif isinstance(results, list):
            return any(
                isinstance(item, dict) and any(v is not None for v in item.values())
                for item in results
            )
        return False

    def check_simple_model_async_output(self, serve_model):
        input_path = IOService._get_input_file_path(self.dir)
        inputs = IOService.read_csv_values(input_path)
        inputs = [r[0] for r in inputs]
        out = serve_model()
        resp = self.ios.submit_smiles_and_get_results(inputs, out.stdout)
        is_result_valid = self._results_are_valid(resp)
        _completed_status = []
        if not is_result_valid:
            self.logger.error("Model output has content problem")
            _completed_status.append(
                (
                    Checks.SIMPLE_MODEL_RUN_ASYNC.value,
                    "Async endpoint did not generate valid values",
                    str(STATUS_CONFIGS.FAILED),
                )
            )
            return _completed_status
        _completed_status.append(
            (
                Checks.SIMPLE_MODEL_RUN_ASYNC.value,
                "Async endpoint has valid values",
                str(STATUS_CONFIGS.PASSED),
            )
        )
        return _completed_status

    def check_simple_model_output(self, run_model, reuse_output=None):
        """
        Run the model on the example input and check its output.

        Parameters
        ----------
        run_model : callable
            run_model(inputs, output, batch) -> result
        reuse_output : str, optional
            An output already produced for the same example input (by
            'ersilia fetch'). It is checked instead of running the model again.
        """
        input_path = IOService._get_input_file_path(self.dir)
        output_path = IOService._get_output_file_path(self.dir)
        if reuse_output:
            self.logger.info(
                f"Reusing the example output from fetch instead of running the model again: {reuse_output}"
            )
            shutil.copyfile(reuse_output, Options.OUTPUT_CSV.value)
        else:
            run_model(inputs=input_path, output=Options.OUTPUT_CSV.value, batch=100)
        output_consistency = self._get_output_consistency()
        if output_consistency == "Fixed":
            res_one = self._find_csv_mismatches(output_path, Options.OUTPUT_CSV.value)
        else:
            res_one = self._check_all_columns_not_null(Options.OUTPUT_CSV.value)
        res_two = self.compare_csv_columns(
            os.path.join(self.dir, PREDEFINED_COLUMN_FILE), Options.OUTPUT_CSV.value
        )
        _completed_status = []
        if res_one[0][-1] == str(STATUS_CONFIGS.FAILED):
            self.logger.error("Model output has content problem")
            _completed_status.append(
                (
                    Checks.SIMPLE_MODEL_RUN.value,
                    res_one[0][1],
                    str(STATUS_CONFIGS.FAILED),
                )
            )
            return _completed_status
        _completed_status.append(
            (
                Checks.SIMPLE_MODEL_RUN.value,
                res_one[0][1],
                str(STATUS_CONFIGS.PASSED),
            )
        )
        first_item = res_two[0]
        _res_two = (Checks.SIMPLE_MODEL_RUN_COLUMNS.value,) + first_item[1:]
        res_two[0] = _res_two
        _completed_status.extend(res_two)
        return _completed_status

    def check_robustness(self, run_example, run_model):
        """
        Robustness test for the Simple Run Model section.

        For non-variable (Fixed) models:
            - Generate 3 example inputs using the example command.
            - Run the model and check that the result is not all null.

        For variable models:
            - Generate 3 example inputs, run the model, check if all null.
            - If all null, generate 5, run again, check if all null.
            - If all null, generate 10, run again, check if all null.
            - If still all null after all attempts, mark as FAILED.
            - A missing output file counts as all null only when the run
              exited with NO_INPUT_PROCESSED_EXIT_CODE (NoInputProcessedError:
              no input gave a result, which generative models do now and
              then). Any other missing output (a crash, a failed serve) fails
              the check at once, as for fixed models.

        Parameters
        ----------
        run_example : callable
            Function to generate example inputs. Signature:
            run_example(n_samples, file_name, simple, mode) -> examples
        run_model : callable
            Function to run the model. Signature:
            run_model(inputs, output, batch) -> result

        Returns
        -------
        list of tuple
            List of (check_name, detail, status) tuples for table rendering.
        """
        output_consistency = self._get_output_consistency()
        is_variable = output_consistency != "Fixed"
        input_path = Options.ROBUSTNESS_INPUT_CSV.value
        output_path = Options.ROBUSTNESS_OUTPUT_CSV.value

        if not is_variable:
            sample_sizes = [3]
        else:
            sample_sizes = [3, 5, 10]

        missing_output = False
        for n_samples in sample_sizes:
            self.logger.info(
                f"Robustness test: generating {n_samples} example inputs "
                f"(output_consistency={output_consistency})"
            )
            # A file left by an earlier attempt must not be read as this one's output
            if os.path.exists(output_path):
                os.remove(output_path)
            result = None
            try:
                run_example(
                    n_samples=n_samples,
                    file_name=input_path,
                    simple=True,
                    mode="random",
                )
                result = run_model(inputs=input_path, output=output_path, batch=100)
            except Exception as e:
                self.logger.error(f"Exception: {e}")

            if not os.path.exists(output_path):
                returncode = getattr(result, "returncode", None)
                if not (is_variable and returncode == NO_INPUT_PROCESSED_EXIT_CODE):
                    return [
                        (
                            Checks.ROBUSTNESS_TEST.value,
                            f"Output file not generated with {n_samples} samples "
                            f"(exit code {returncode})",
                            str(STATUS_CONFIGS.FAILED),
                        )
                    ]
                missing_output = True
                self.logger.warning(
                    f"Robustness test: no input processed with {n_samples} samples "
                    f"(exit code {returncode}); treating as all null"
                )
                continue

            null_check = self._check_all_columns_not_null(output_path)
            all_null = null_check[0][-1] == str(STATUS_CONFIGS.FAILED)

            if not all_null:
                detail = (
                    f"Passed with {n_samples} sample(s); not all output values are null"
                )
                return [
                    (
                        Checks.ROBUSTNESS_TEST.value,
                        detail,
                        str(STATUS_CONFIGS.PASSED),
                    )
                ]

            self.logger.warning(
                f"Robustness test: all null output with {n_samples} samples"
            )

        if is_variable:
            detail = (
                "All outputs were null across 3, 5, and 10 sample attempts "
                "for variable output consistency model"
            )
            if missing_output:
                detail += " (no input processed in at least one attempt)"
        else:
            detail = "All outputs were null with 3 samples"

        return [
            (
                Checks.ROBUSTNESS_TEST.value,
                detail,
                str(STATUS_CONFIGS.FAILED),
            )
        ]

    def check_consistent_output(self, run_example, run_model):
        """
        Check if the model produces consistent output.

        Parameters
        ----------
        run_example : callable
            Function to generate example input.
        run_model : callable
            Function to run the model.
        """
        self.logger.debug("Confirming model produces consistent output...")

        def compute_rmse(y_true, y_pred):
            return sum((yt - yp) ** 2 for yt, yp in zip(y_true, y_pred)) ** 0.5 / len(
                y_true
            )

        def _compare_output_strings(output1, output2):
            return fuzz.ratio(output1, output2)

        def _to_float(value):
            try:
                return float(value)
            except (TypeError, ValueError):
                return None

        def validate_output(output1, output2):
            # csv.DictReader yields strings, so numeric values must be parsed
            # before comparing; otherwise a last-digit difference fails the
            # fuzzy string match.
            if output1 == output2:
                return
            num1, num2 = _to_float(output1), _to_float(output2)
            if num1 is not None and num2 is not None:
                if math.isnan(num1) and math.isnan(num2):
                    return
                if not math.isclose(num1, num2, rel_tol=0, abs_tol=1e-4):
                    echo_exceptions(
                        f"Model output is inconsistent. Two consecutive numeric outputs differ by more than 1e-4: [{num1}, {num2}]",
                        ClickInterface(),
                    )
                    raise ValueError
                return

            if isinstance(output1, (float, int)):
                rmse = compute_rmse([output1], [output2])
                if rmse > 0.1:
                    echo_exceptions(
                        f"Model output is inconsistent. The RMSE between two consequetive outputs found to be > 10%:[{rmse * 100}]",
                        ClickInterface(),
                    )
                    raise ValueError

                rho, _ = spearmanr([output1], [output2])
                if rho < 0.5:
                    echo_exceptions(
                        f"Model output is inconsistent. The Spearman correlation between two consecutive outputs found to be < 50%",
                        ClickInterface(),
                    )
                    raise ValueError

            elif isinstance(output1, list):
                rmse = compute_rmse(output1, output2)
                if rmse > 0.1:
                    echo_exceptions(
                        f"Model output is inconsistent. The RMSE between two consecutive outputs found to be > 10%:[{rmse * 100}]",
                        ClickInterface(),
                    )
                    raise ValueError

                rho, _ = spearmanr(output1, output2)

                if rho < 0.5:
                    echo_exceptions(
                        f"Model output is inconsistent. The Spearman correlation between two consecutive outputs found to be < 50%",
                        ClickInterface(),
                    )
                    raise ValueError

            elif isinstance(output1, str):
                if _compare_output_strings(output1, output2) <= 95:
                    echo_exceptions(
                        f"Model output is inconsistent. The Fuzz ratio correlation between two consecutive outputs found to be <= 95%",
                        ClickInterface(),
                    )
                    raise ValueError

        def read_csv(file_path):
            absolute_path = os.path.abspath(file_path)
            if not os.path.exists(absolute_path):
                echo_exceptions(f"File not found: {absolute_path}", ClickInterface())

            with open(absolute_path, mode="r") as csv_file:
                reader = csv.DictReader(csv_file)
                self.logger.info(f"Reading csv at consistency outout section: {reader}")
                return [row for row in reader]

        output1_path = os.path.abspath(Options.OUTPUT1_CSV.value)
        output2_path = os.path.abspath(Options.OUTPUT2_CSV.value)

        self.logger.debug("Confirming model produces consistent output...")

        input = self.get_inputs(types="csv")

        run_model(inputs=input, output=output1_path, batch=100)
        run_model(inputs=input, output=output2_path, batch=100)
        self.original_data_list = self._get_original_data_list("csv", input)
        check_status_one = self._check_csv(output1_path, input_type="csv")
        self.original_data_list = self._get_original_data_list("csv", input)
        check_status_two = self._check_csv(output2_path, input_type="csv")
        _completed_status = []
        if check_status_one[-1] == str(STATUS_CONFIGS.FAILED) or check_status_two[
            -1
        ] == str(STATUS_CONFIGS.FAILED):
            self.logger.error("Model output has content problem")
            _completed_status.append(
                (
                    Checks.MODEL_CONSISTENCY.value,
                    check_status_one[1],
                    str(STATUS_CONFIGS.FAILED),
                )
            )
            return _completed_status
        else:
            data1 = read_csv(output1_path)
            data2 = read_csv(output2_path)

            try:
                for res1, res2 in zip(data1, data2):
                    for key in res1:
                        if key in res2:
                            validate_output(res1[key], res2[key])
                        else:
                            raise KeyError(f"Key '{key}' not found in second result.")
                _completed_status.append(
                    (
                        Checks.MODEL_CONSISTENCY.value,
                        Checks.CONSISTENCY.value,
                        str(STATUS_CONFIGS.PASSED),
                    )
                )
            except ValueError:
                _completed_status.append(
                    (
                        Checks.MODEL_CONSISTENCY.value,
                        Checks.INCONSISTENCY.value,
                        str(STATUS_CONFIGS.FAILED),
                    )
                )
        return _completed_status
