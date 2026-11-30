import datetime as dt
import hashlib

import numpy as np
import pandas as pd
import pytest

import closedloop as cl
from closedloop.audit import main


def stocks(leak=0.0):
    t = np.linspace(0, 10, 11)
    a = 5.0 * np.exp(-0.3 * t)
    rows = [(ti, "CO2", ai) for ti, ai in zip(t, a)]
    rows += [(ti, "CH2O", 5.0 - ai) for ti, ai in zip(t, a)]
    rows += [(ti, "O2", 2.0 + (5.0 - ai) - leak * ti) for ti, ai in zip(t, a)]
    rows += [(ti, "H2O", 20.0 - (5.0 - ai)) for ti, ai in zip(t, a)]
    return pd.DataFrame(rows, columns=["time", "species", "amount"])


def test_report_states_pass_and_lists_every_element():
    html = cl.render_report(cl.audit_conservation(stocks()), subject="Photosynthesis <test>", date=dt.date(2026, 11, 30))
    assert "PASS. All elements conserve within tolerance." in html
    assert "Photosynthesis &lt;test&gt;" in html and "2026-11-30" in html
    for el in ("C", "H", "O"):
        assert f"<tr><td>{el}</td>" in html
    assert html.count("<svg") == 3


def test_report_names_failing_elements():
    result = cl.audit_conservation(stocks(leak=0.01))
    html = cl.render_report(result, subject="Leaky model", prepared_for="A client", inputs={"stocks.csv": "ab" * 32})
    assert not result.passed
    assert "FAIL. 1 of 3 elements fail: O." in html
    assert "A client" in html and "ab" * 32 in html


def test_subject_is_required():
    with pytest.raises(ValueError, match="subject"):
        cl.render_report(cl.audit_conservation(stocks()), subject=" ")


def test_cli_writes_report_with_file_digest(tmp_path, capsys):
    path = tmp_path / "stocks.csv"
    stocks().to_csv(path, index=False)
    out = tmp_path / "audit.html"
    assert main([str(path), "--report", str(out), "--subject", "Run 1"]) == 0
    html = out.read_text()
    assert hashlib.sha256(path.read_bytes()).hexdigest() in html
    assert cl.file_digest(path) == hashlib.sha256(path.read_bytes()).hexdigest()


def test_cli_report_requires_subject(tmp_path):
    path = tmp_path / "stocks.csv"
    stocks().to_csv(path, index=False)
    with pytest.raises(SystemExit):
        main([str(path), "--report", str(tmp_path / "a.html")])
