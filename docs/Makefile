SITE ?= auger:/var/www/auger.ijs.si/nrgljubljana/site/
# Older OpenSSH clients already use legacy SCP and omit -O from their usage.
SCP_FLAGS ?= $(shell LC_ALL=C scp 2>&1 | grep -q '^usage: scp \[-[^]]*O' && printf '%s' -O)

.PHONY: all upload serve clean

all: site

site: mkdocs.yml README.mkdocs $(shell find docs -type f)
	python3 -m mkdocs build --strict -f mkdocs.yml

upload: site
	scp $(SCP_FLAGS) -r site/* "$(SITE)"

serve:
	python3 -m mkdocs serve -f mkdocs.yml

clean:
	rm -rf site/
