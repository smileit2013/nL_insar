##
## Makefile: compilation script for th NL-SAR Toolbox
##
## This file is part of NL-SAR Toolbox version 1.0.
##
## Copyright Charles-Alban Deledalle (2016)
## Email charles-alban.deledalle@math.u-bordeaux.fr
##
## This software is a computer program whose purpose is to provide a
## suite of tools to manipulate SAR images.
##
## This software is governed by the CeCILL license under French law and
## abiding by the rules of distribution of free software. You can use,
## modify and/ or redistribute the software under the terms of the CeCILL
## license as circulated by CEA, CNRS and INRIA at the following URL
## "http://www.cecill.info".
##
## As a counterpart to the access to the source code and rights to copy,
## modify and redistribute granted by the license, users are provided only
## with a limited warranty and the software's author, the holder of the
## economic rights, and the successive licensors have only limited
## liability.
##
## In this respect, the user's attention is drawn to the risks associated
## with loading, using, modifying and/or developing or reproducing the
## software by the user in light of its specific status of free software,
## that may mean that it is complicated to manipulate, and that also
## therefore means that it is reserved for developers and experienced
## professionals having in-depth computer knowledge. Users are therefore
## encouraged to load and test the software's suitability as regards their
## requirements in conditions enabling the security of their systems and/or
## data to be ensured and, more generally, to use and operate it in the
## same conditions as regards security.
##
## The fact that you are presently reading this means that you have had
## knowledge of the CeCILL license and that you accept its terms.
##
##
## Started on  Wed Jul 24 14:55:39 2013 Charles-Alban Deledalle
## Last update Fri Jul 22 16:53:56 2016 Charles-Alban Deledalle
##

MAKEFILE_RULES=Makefile.rules
MAKEFILE_DEPS=Makefile.deps

include $(MAKEFILE_RULES)

CFLAGS=$(CFLAGS_LIB) $(CFLAGS_COMMON) #-pg
LDFLAGS=$(LDFLAGS_LIB) $(LDFLAGS_COMMON) #-pg
# gprof -pg

SRCWEAK=tools/sarerror.c tools/sarprintf.c tools/sarwaitbar.c \
	tools/matrixtools.c tools/inv_func.c \
	data/iorat.c data/iotiff.c data/iobin.c data/ioxima.c data/iosar.c \
	data/ioceos.c data/ioenvi.c data/iohdf5.c \
	data/ionetpbm.c \
	data/sardata.c data/rgbdata.c data/fltdata.c \
	data/sar2rgb.c \
	algos/carfilter/sarboxcar.c \
	algos/carfilter/sardiskcar.c \
	algos/carfilter/sargausscar.c \
	algos/carfilter/fltboxcar.c \
	algos/carfilter/fltdilate.c \
	algos/nlsar/nlsar.c \
	algos/nlsar/sardiagload.c \
	algos/nlsar/sarsimstats.c \
	algos/nlsar/sarsim_glrwishart.c \
	algos/nlsar/sarsim_klwishart.c \
	algos/nlsar/sarsim_geowishart.c \
	algos/nlsar/sarsim_logwishart.c \
	algos/nlsar/phi.c \
	algos/nlsar/spirale.c \
	algos/nlsar/getweights.c \
	algos/noisegen/noisegen.c \
	algos/noiseest/noiseest.c \
	algos/mulog/mulog.c \
	algos/mulog/bm3d/bm3d.cpp \
	algos/mulog/bm3d/lib_transforms.cpp \
	algos/mulog/bm3d/mt19937ar.c \
	algos/mulog/bm3d/utilities.cpp \
	algos/mulog/bm3dwrap.cpp

SRC= $(SRCWEAK) interfaces/lib/sarprintf.c interfaces/lib/sarwaitbar.c

DSTWEAKT=$(SRCWEAK:.c=.o)
DSTWEAK=$(DSTWEAKT:.cpp=.o)
DSTT=	$(SRC:.c=.o)
DST=	$(DSTT:.cpp=.o)


.SUFFIXES : .c .cpp .o .$(LDEXT)

TARGETS=lib/libnlsartoolbox.a lib/libnlsartoolbox_weak.a lib/libnlsartoolbox.$(LDEXT)

all:	$(TARGETS)
	[ "$(DOCLI)" != "1" ]       || make -C interfaces/cli
	[ "$(DOIDL)" != "1" ]       || make -C interfaces/idl
	[ "$(DOMEX)" != "1" ]       || make -C interfaces/mex
	[ "$(DOPYTHON)" != "1" ]    || make -C interfaces/python
	[ "$(DOPYTHON3)" != "1" ]   || make -C interfaces/python3
	[ "$(DOPOLSARPRO)" != "1" ] || make -C interfaces/polsarpro
	[ "$(DODOC)" != "1" ]       || make -C doc

-include $(MAKEFILE_DEPS)

lib/libnlsartoolbox.a: $(DST)
	mkdir -p lib
	ar cr $@ $(DST)
	ranlib $@

lib/libnlsartoolbox_weak.a: $(DSTWEAK)
	mkdir -p lib
	ar cr $@ $(DSTWEAK)
	ranlib $@

lib/libnlsartoolbox.$(LDEXT): $(DST)
	mkdir -p lib
	$(CC) -shared -o $@ $(DST) $(LDFLAGS)

.c.o:
	$(CC) $(CFLAGS) -c $< -o $@

.cpp.o:
	$(CPP) $(CFLAGS) -c $< -o $@

pack:
	mkdir -p build/`uname`-$(ARCH)/lib
	cp -f $(TARGETS) build/`uname`-$(ARCH)/lib/
	[ "$(DOCLI)" != "1" ]       || make -C interfaces/cli pack
	[ "$(DOIDL)" != "1" ]       || make -C interfaces/idl pack
	[ "$(DOMEX)" != "1" ]       || make -C interfaces/mex pack
	[ "$(DOPYTHON)" != "1" ]    || make -C interfaces/python pack
	[ "$(DOPYTHON3)" != "1" ]   || make -C interfaces/python3 pack
	make -C interfaces/lib pack

install:
	install -m 0755 $(TARGETS) $(PREFIX)/lib/
	make -C interfaces/lib install
	[ "$(DOCLI)" != "1" ]       || make -C interfaces/cli install
	[ "$(DOIDL)" != "1" ]       || make -C interfaces/idl install
	[ "$(DOMEX)" != "1" ]       || make -C interfaces/mex install
	[ "$(DOPYTHON)" != "1" ]    || make -C interfaces/python install
	[ "$(DOPYTHON3)" != "1" ]   || make -C interfaces/python3 install
	[ "$(DOPOLSARPRO)" != "1" ] || make -C interfaces/polsarpro install

depend:
	$(CC) -MM $(CFLAGS) $(SRC) > $(MAKEFILE_DEPS)
	[ "$(DOCLI)" != "1" ]       || make -C interfaces/cli depend
	[ "$(DOIDL)" != "1" ]       || make -C interfaces/idl depend
	[ "$(DOMEX)" != "1" ]       || make -C interfaces/mex depend
	[ "$(DOPYTHON)" != "1" ]    || make -C interfaces/python depend
	[ "$(DOPYTHON3)" != "1" ]   || make -C interfaces/python3 depend
	[ "$(DOPOLSARPRO)" != "1" ] || make -C interfaces/polsarpro depend

clean:
	rm -f  *.o *~ $(DST)
	[ "$(DOCLI)" != "1" ]       || make -C interfaces/cli clean
	[ "$(DOIDL)" != "1" ]       || make -C interfaces/idl clean
	[ "$(DOMEX)" != "1" ]       || make -C interfaces/mex clean
	[ "$(DOPYTHON)" != "1" ]    || make -C interfaces/python clean
	[ "$(DOPYTHON3)" != "1" ]   || make -C interfaces/python3 clean
	[ "$(DOPOLSARPRO)" != "1" ] || make -C interfaces/polsarpro clean
	[ "$(DODOC)" != "1" ]       || make -C doc clean

distclean: clean
	[ "$(DOCLI)" != "1" ]       || make -C interfaces/cli distclean
	[ "$(DOIDL)" != "1" ]       || make -C interfaces/idl distclean
	[ "$(DOMEX)" != "1" ]       || make -C interfaces/mex distclean
	[ "$(DOPYTHON)" != "1" ]    || make -C interfaces/python distclean
	[ "$(DOPYTHON3)" != "1" ]   || make -C interfaces/python3 distclean
	[ "$(DOPOLSARPRO)" != "1" ] || make -C interfaces/polsarpro distclean
	[ "$(DODOC)" != "1" ]       || make -C doc distclean
	rm -f $(TARGETS) $(MAKEFILE_RULES) $(MAKEFILE_DEPS) lib/*
