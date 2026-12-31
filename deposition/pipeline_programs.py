import gemmi
from deposition.load import ispyb_xml_to_dict

PIPELINE_PARAMETERS = {
    "autoPROC 1.0.5 (20240123 - see: http://www.globalphasing.com/autoproc/)": [
        {
            "name": "autoPROC",
            "classification": "\"data reduction\"",
            "version": "20240123",
            "location": "http://www.globalphasing.com/autoproc/",
        },
        {"name": "Aimless", "classification": "\"data scaling\""},
        {"name": "XDS", "classification": "\"data reduction\""},
    ],
    "autoPROC 1.0.5 (20230614 - see: http://www.globalphasing.com/autoproc/)": [
        {
            "name": "autoPROC",
            "classification": "\"data reduction\"",
            "version": "20230614",
            "location": "http://www.globalphasing.com/autoproc/",
        },
        {"name": "Aimless", "classification": "\"data scaling\""},
        {"name": "XDS", "classification": "\"data reduction\""},
    ],
    "autoPROC 20260424 (see: http://www.globalphasing.com/autoproc/)": [
        {
            "name": "autoPROC",
            "classification": "\"data reduction\"",
            "version": "20260424",
            "location": "http://www.globalphasing.com/autoproc/",
        },
        {"name": "Aimless", "classification": "\"data scaling\""},
        {"name": "XDS", "classification": "\"data reduction\""},
    ],
    "autoPROC 1.0.5 (20211020 - see: http://www.globalphasing.com/autoproc/)": [
        {
            "name": "autoPROC",
            "classification": "\"data reduction\"",
            "version": "20211020",
            "location": "http://www.globalphasing.com/autoproc/",
        },
        {"name": "Aimless", "classification": "\"data scaling\""},
        {"name": "XDS", "classification": "\"data reduction\""},
    ],
    "fast_dp": [
        {"name": "FAST_DP", "classification": "\"data reduction\""},
        {"name": "Aimless", "classification": "\"data scaling\""},
        {"name": "XDS", "classification": "\"data reduction\""},
    ],
    "default": [
        {"name": "DIMPLE", "classification": "\"phasing\"", "type": "program"},
        {"name": "PHASER", "classification": "\"phasing\""},
        {"name": "Coot", "classification": "\"model building\""},
        {
            "name": "gemmi",
            "classification": "\"data extraction\"",
            "version": f"{gemmi.__version__}",
            "location": "https://github.com/project-gemmi/gemmi",
        },
    ],
}


def xml_path_to_pipeline_programs(xml_path: str, default=True) -> str:
    ispyb_dict = ispyb_xml_to_dict(xml_path)
    program = ispyb_dict[
        "AutoProcContainer.AutoProcProgramContainer.AutoProcProgram.processingPrograms"
    ]
    if program is None:
        raise ValueError(f"No processing program found in the XML: {xml_path}")
    # program is a string which we need to clean and extract to use as a key
    if default:
        return [*PIPELINE_PARAMETERS.get(program, []), *PIPELINE_PARAMETERS['default']]
    return [*PIPELINE_PARAMETERS.get(program, [])]
