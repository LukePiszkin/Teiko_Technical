.PHONY: setup pipeline dashboard

setup:
	pip install -r requirements.txt

pipeline:
	rm -f cell_counts.db
	python load_data.py
	python analysis_full.py

dashboard:
	python dashboard.py