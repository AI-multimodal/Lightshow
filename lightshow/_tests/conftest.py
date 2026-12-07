import random
from copy import deepcopy
from functools import cache
from pathlib import Path

import pytest
from pymatgen.core.structure import Structure

from lightshow import Database

STRUCTURE_FILES_PATH = Path(__file__).parent / Path("structure_files")

SPECTRA_FILES_PATH = Path.cwd() / Path("notebooks") / Path("spectra_files")

SAMPLE_FILES_PATH = (
    Path.cwd() / Path("lightshow") / Path("_tests") / Path("sample_files")
)


@pytest.fixture
def test_structure_names():
    return [
        "mp-390",
        # "mvc-11115",  # No longer in v2 API
        "mp-1215",
        "mp-1840",
        "mp-2657",
        "mp-2664",
        "mp-430",
        "mp-458",
        "mp-10734",
    ]


@pytest.fixture
def test_from_materials_project_structure_names():
    return [
        "mp-390",
        "mp-1215",
        "mp-1840",
        "mp-2657",
        "mp-2664",
        "mp-430",
        "mp-458",
        "mp-10734",
        "mp-1203",
    ]


@pytest.fixture
def database_from_file():
    dat = Database.from_files(STRUCTURE_FILES_PATH, filename="POSCAR")
    return deepcopy(dat)


@cache
def _database_for_stress_test():
    # Materials Project accepts only one wildcard chemical system per search.
    ti = Database.from_materials_project(chemsys="Ti-*")
    mn_o = Database.from_materials_project(chemsys="Mn-O-*")
    structures = {**ti.structures, **mn_o.structures}
    metadata = {**ti.metadata, **mn_o.metadata}
    keys = random.Random(123).sample(sorted(structures), 100)
    return Database(
        structures={key: structures[key] for key in keys},
        metadata={key: metadata[key] for key in keys},
    )


@pytest.fixture
def database_for_stress_test():
    return deepcopy(_database_for_stress_test())


def get_mpids_for_stress_test():
    db = _database_for_stress_test()
    return list(db._structures.keys())


@pytest.fixture
def dummy_potcar_file_directory():
    return str(Path(__file__).parent.resolve() / Path("dummy_potcar_files"))


@pytest.fixture
def dummy_psp_file_directory():
    return str(Path(__file__).parent.resolve() / Path("dummy_psp_files"))


@pytest.fixture
def dummy_chpsp_file_directory():
    return str(Path(__file__).parent.resolve() / Path("dummy_chpsp_files"))


@pytest.fixture
def mp_Structure_mp390():
    return Structure.from_file(
        STRUCTURE_FILES_PATH / Path("mp-390") / Path("POSCAR")
    )


@pytest.fixture
def spectra_file_directory():
    return SPECTRA_FILES_PATH


@pytest.fixture
def sample_file_directory():
    return SAMPLE_FILES_PATH
