"""Web interface for the TPM calculator.

The "business logic" (compute_tpm, parse_counts, group_samples, compare_groups)
comes from tpm.py, this file only adds the web page around it.

Usage:
    python tpm_web.py
then open http://127.0.0.1:5000/ in the browser.
Press Ctrl-C to stop it.
"""

import os

from flask import Flask, render_template_string, request

from tpm import compare_groups, compute_tpm, group_samples, parse_counts

app = Flask(__name__)

EXAMPLE_FILE = os.path.join(os.path.dirname(__file__), "counts.csv")

PAGE = """
<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <title>TPM calculator</title>
  <style>
    body { font-family: sans-serif; max-width: 900px; margin: 30px auto; padding: 0 16px; color: #222; }
    h1 { color: #127E87; }
    h2 { color: #315C70; margin-top: 36px; }
    textarea { width: 100%; height: 200px; font-family: monospace; }
    button { background: #127E87; color: white; border: none; padding: 8px 20px; border-radius: 6px; cursor: pointer; }
    table { border-collapse: collapse; margin-top: 20px; }
    th, td { border: 1px solid #ccc; padding: 4px 12px; text-align: right; }
    th:first-child, td:first-child { text-align: left; }
    th { background: #edf8f7; }
    tr.up td { background: #fde2e1; }
    tr.down td { background: #dde9fb; }
    .error { color: #b00020; font-weight: bold; }
    .note { color: #555; font-size: 14px; }
  </style>
</head>
<body>
  <h1>TPM calculator</h1>
  <p>Paste RNA-seq read counts as CSV (columns: <code>gene,length,sample1,sample2,...</code>,
     length in base pairs) or upload a CSV file, and get TPM (Transcripts Per Million) values.
     Name replicates like <code>control_1</code>, <code>control_2</code> to compare groups.</p>

  <form method="post" enctype="multipart/form-data">
    <textarea name="data">{{ data }}</textarea>
    <p>or upload a file: <input type="file" name="file" accept=".csv"></p>
    {% if groups|length >= 2 %}
    <p>Compare
      <select name="compare">{% for g in groups %}<option {% if g == compare %}selected{% endif %}>{{ g }}</option>{% endfor %}</select>
      vs
      <select name="reference">{% for g in groups %}<option {% if g == reference %}selected{% endif %}>{{ g }}</option>{% endfor %}</select>
    </p>
    {% endif %}
    <button type="submit">Calculate TPM</button>
  </form>

  {% if error %}<p class="error">{{ error }}</p>{% endif %}

  {% if rows %}
  <h2>TPM</h2>
  <table>
    <tr><th>gene</th>{% for s in samples %}<th>{{ s }}</th>{% endfor %}</tr>
    {% for gene, values in rows %}
    <tr><td>{{ gene }}</td>{% for v in values %}<td>{{ "%.1f"|format(v) }}</td>{% endfor %}</tr>
    {% endfor %}
    <tr><th>total</th>{% for t in totals %}<th>{{ "%.0f"|format(t) }}</th>{% endfor %}</tr>
  </table>
  {% endif %}

  {% if comparison %}
  <h2>{{ compare }} vs {{ reference }}</h2>
  <p class="note">log2 fold change of the mean TPM (+1 pseudocount). 1 = twice as high, -1 = half.
     Genes with |log2FC| &ge; 1 are marked <b>up</b> (red) or <b>down</b> (blue).</p>
  <table>
    <tr><th>gene</th><th>mean {{ reference }}</th><th>mean {{ compare }}</th><th>log2FC</th><th>change</th></tr>
    {% for r in comparison %}
    <tr class="{{ r.change }}"><td>{{ r.gene }}</td><td>{{ "%.1f"|format(r.mean_reference) }}</td>
      <td>{{ "%.1f"|format(r.mean_compare) }}</td><td>{{ "%.2f"|format(r.log2fc) }}</td><td>{{ r.change }}</td></tr>
    {% endfor %}
  </table>
  {% endif %}
</body>
</html>
"""


@app.route("/", methods=["GET", "POST"])
def index():
    with open(EXAMPLE_FILE) as fh:
        data = fh.read()
    samples, rows, totals, error = [], [], [], None
    groups, reference, compare, comparison = {}, None, None, []

    if request.method == "POST":
        uploaded = request.files.get("file")
        if uploaded and uploaded.filename:
            data = uploaded.read().decode("utf-8")
        else:
            data = request.form.get("data", "")

    try:
        genes, lengths, counts = parse_counts(data.strip().splitlines())
        groups = group_samples(list(counts))
        if request.method == "POST":
            tpm = {sample: compute_tpm(values, lengths) for sample, values in counts.items()}
            samples = list(tpm)
            rows = [(gene, [tpm[s][i] for s in samples]) for i, gene in enumerate(genes)]
            totals = [sum(tpm[s]) for s in samples]

            if len(groups) >= 2:
                names = list(groups)
                reference = request.form.get("reference") if request.form.get("reference") in groups else names[0]
                compare = request.form.get("compare") if request.form.get("compare") in groups else names[1]
                if compare == reference:
                    error = "Please choose two different groups to compare."
                else:
                    comparison = compare_groups(genes, tpm, groups[reference], groups[compare])
        elif len(groups) >= 2:
            reference, compare = list(groups)[:2]
    except Exception as err:
        error = f"Could not read the data: {err}"

    return render_template_string(PAGE, data=data, samples=samples, rows=rows, totals=totals, error=error,
                                  groups=groups, reference=reference, compare=compare, comparison=comparison)


if __name__ == "__main__":
    app.run(debug=True)
