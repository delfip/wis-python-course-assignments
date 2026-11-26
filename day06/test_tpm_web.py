"""Tests for the Flask web interface in tpm_web.py.

Flask's test client sends requests to the app without starting a real server.

Run from the repository root with:
    python -m pytest day06
"""

import io
import os

import pytest

from tpm_web import app


@pytest.fixture
def client():
    return app.test_client()


def test_page_loads_with_example_data(client):
    response = client.get("/")
    assert response.status_code == 200
    html = response.get_data(as_text=True)
    assert "TPM calculator" in html
    assert "GAPDH,1875" in html  # the text box is pre-filled
    assert "<table>" not in html  # no results before clicking the button


def test_calculate_from_text(client):
    data = "gene,length,s1\nA,1000,100\nB,2000,100\n"
    html = client.post("/", data={"data": data}).get_data(as_text=True)
    assert "<td>A</td><td>666666.7</td>" in html
    assert "<td>B</td><td>333333.3</td>" in html
    assert "<th>1000000</th>" in html


def test_calculate_from_uploaded_file(client):
    upload = (io.BytesIO(b"gene,length,s1\nA,1000,100\nB,2000,100\n"), "counts.csv")
    response = client.post("/", data={"data": "", "file": upload}, content_type="multipart/form-data")
    html = response.get_data(as_text=True)
    assert "<td>A</td><td>666666.7</td>" in html


def test_bad_data_shows_error(client):
    response = client.post("/", data={"data": "gene,length,s1\nA,abc,10"})
    assert response.status_code == 200  # the page does not crash
    assert "Could not read the data" in response.get_data(as_text=True)


def test_empty_data_shows_error(client):
    response = client.post("/", data={"data": ""})
    assert response.status_code == 200
    assert "Could not read the data" in response.get_data(as_text=True)


# ---------- group comparison (day 6) ----------

def test_group_choice_shown_for_example_data(client):
    html = client.get("/").get_data(as_text=True)
    assert '<select name="compare">' in html
    assert "<option selected>treated</option>" in html
    assert "<option selected>control</option>" in html


def test_comparison_table(client):
    with open(os.path.join(os.path.dirname(__file__), "counts.csv")) as fh:
        data = fh.read()
    html = client.post("/", data={"data": data, "reference": "control", "compare": "treated"}).get_data(as_text=True)
    assert "<h2>treated vs control</h2>" in html
    assert '<tr class="up"><td>IL6</td>' in html
    assert '<tr class="down"><td>MYC</td>' in html


def test_comparison_other_direction(client):
    # X is 10% of the reads in a, 90% in b -> X is lower in a than in b
    data = "gene,length,a_1,b_1\nX,1000,10,90\nY,1000,90,10\n"
    html = client.post("/", data={"data": data, "reference": "b", "compare": "a"}).get_data(as_text=True)
    assert "<h2>a vs b</h2>" in html
    assert '<tr class="down"><td>X</td>' in html


def test_same_group_twice_shows_error(client):
    data = "gene,length,a_1,b_1\nX,1000,10,90\n"
    html = client.post("/", data={"data": data, "reference": "a", "compare": "a"}).get_data(as_text=True)
    assert "Please choose two different groups" in html


def test_no_comparison_with_one_group(client):
    data = "gene,length,s_1,s_2\nX,1000,10,90\n"
    html = client.post("/", data={"data": data}).get_data(as_text=True)
    assert "<h2>TPM</h2>" in html
    assert "<select" not in html
    assert " vs " not in html
