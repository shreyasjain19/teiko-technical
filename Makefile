PYTHON = python

.PHONY: setup pipeline dashboard

setup:
	$(PYTHON) -m pip install --upgrade pip
	$(PYTHON) -m pip install -r requirements.txt

pipeline:
	$(PYTHON) load_data.py
	$(PYTHON) initial_analysis.py
	$(PYTHON) statistical_analysis.py
	$(PYTHON) data_subset_analysis.py

dashboard:
	$(PYTHON) app.py