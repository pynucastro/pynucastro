# Minimal makefile for Sphinx documentation
#

# You can set these variables from the command line.
SPHINXOPTS    = -n
SPHINXBUILD   = sphinx-build
SPHINXPROJ    = pynucastro
SOURCEDIR     = source
BUILDDIR      = build

# Put it first so that "make" without argument is like "make help".
help:
	@$(SPHINXBUILD) -M help "$(SOURCEDIR)" "$(BUILDDIR)" $(SPHINXOPTS) $(O)

.PHONY: help Makefile

SKIP_EXECUTE ?=

# Catch-all target: route all unknown targets to Sphinx using the new
# "make mode" option.  $(O) is meant as a shortcut for $(SPHINXOPTS).
%: Makefile

# Reuse existing files when skipping notebooks, but support a fresh checkout.
	if [ "$(SKIP_EXECUTE)" != TRUE ] || [ ! -s source/zenodo.bibtex.txt ]; then \
		curl -L -H 'Accept: application/x-bibtex' https://zenodo.org/api/records/1202434 > source/zenodo.bibtex.txt; \
	fi
	if [ "$(SKIP_EXECUTE)" != TRUE ] || [ ! -s source/changelog.md ]; then \
		python parse_changelog.py ../CHANGES.md > source/changelog.md; \
	fi
	python authors.py
	@$(SPHINXBUILD) -M $@ "$(SOURCEDIR)" "$(BUILDDIR)" $(SPHINXOPTS) $(O)

clean:
	rm -rf build
	rm -f source/changelog.md
	rm -f source/zenodo.bibtex.txt
