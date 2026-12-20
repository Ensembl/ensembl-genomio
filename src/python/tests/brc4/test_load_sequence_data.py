# See the NOTICE file distributed with this work for additional information
# regarding copyright ownership.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
"""Unit testing of `ensembl.brc4.runnable.load_sequence_data` module."""

import importlib
from pathlib import Path
import sys
from types import ModuleType
from typing import Any
from unittest.mock import Mock

import pytest


@pytest.fixture(name="runnable")
def fixture_runnable(monkeypatch: pytest.MonkeyPatch) -> Any:
    """Return a bare `load_sequence_data` runnable, with a stub `eHive` module if it isn't installed."""
    if "eHive" not in sys.modules:
        stub = ModuleType("eHive")
        stub.BaseRunnable = type("BaseRunnable", (), {})  # type: ignore[attr-defined]
        monkeypatch.setitem(sys.modules, "eHive", stub)
    module = importlib.import_module("ensembl.brc4.runnable.load_sequence_data")
    runnable_class = module.load_sequence_data
    return runnable_class.__new__(runnable_class)


def test_update_db_single_group(runnable: Any, tmp_path: Path) -> None:
    """Tests that `update_db_single_group()` writes a single UPDATE statement and runs it."""
    run_requests = []
    runnable.run_sql_req = lambda sql, log_pfx, from_file=False: run_requests.append(
        (sql, log_pfx, from_file, Path(sql).read_text())
    )

    work_dir = str(tmp_path / "coord_system_tag_update")
    runnable.update_db_single_group(
        {"value": runnable.quote_or_null("chromosome")},
        "seq_region_attrib",
        work_dir,
        where="attrib_type_id = 7 and seq_region_id in (1,2)",
    )

    assert run_requests == [
        (
            str(Path(work_dir) / "update.sql"),
            str(Path(work_dir) / "update"),
            True,
            (
                "UPDATE seq_region_attrib SET value = 'chromosome' "
                "WHERE attrib_type_id = 7 and seq_region_id in (1,2);\n"
            ),
        )
    ]


def test_update_db_single_group_nothing_to_do(runnable: Any, tmp_path: Path) -> None:
    """Tests that `update_db_single_group()` does nothing without columns to update."""
    runnable.run_sql_req = Mock()
    runnable.update_db_single_group({}, "seq_region_attrib", str(tmp_path))
    runnable.run_sql_req.assert_not_called()
