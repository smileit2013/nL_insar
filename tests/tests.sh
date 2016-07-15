#!/bin/sh
## tests.sh: test of the NL-SAR filter
##
## This file is part of NL-SAR Toolbox version 0.1.
##
## Copyright Charles-Alban Deledalle (2013)
## Email charles-alban.deledalle@math.u-bordeaux1.fr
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
## Started on  Wed Jul 24 16:10:55 2013 Charles-Alban Deledalle
## Last update Wed Jul 24 16:17:27 2013 Charles-Alban Deledalle
##
#!/bin/sh

if ! which sarnoise > /dev/null 2> /dev/null ; then
    echo Compile first
fi

PATH=`pwd`"/..:$PATH"

tmpdir=`mktemp -d`

dim=3
L=1
size=256
hG=2;
hW=12
hP=5

if which valgrind > /dev/null 2> /dev/null ; then
    echo "Perform tests on memory (valgrind)"

    valgrind sarnoise $tmpdir/noise.rat 8 8 $dim $L
    if [ $? != 0 ] ; then
	exit 2
    fi
    valgrind sarmire  $tmpdir/mire.rat 64 64 $dim $L
    if [ $? != 0 ] ; then
	exit 2
    fi
    valgrind sargausscar $tmpdir/mire.rat $tmpdir/mire_gausscar_cli.rat $hG
    if [ $? != 0 ] ; then
	exit 2
    fi
    valgrind sarnlsar    $tmpdir/mire.rat $tmpdir/mire_nlsar_cli.rat $L 3 3 1 $tmpdir/noise.rat
    if [ $? != 0 ] ; then
	exit 2
    fi
fi

echo "Perform tests on CLI bindings"

sarnoise $tmpdir/noise.rat 256 256 $dim $L
sarmire  $tmpdir/mire.rat  $size $size $dim $L
sargausscar $tmpdir/mire.rat $tmpdir/mire_gausscar_cli.rat $hG
time sarnlsar    $tmpdir/mire.rat $tmpdir/mire_nlsar_cli.rat $L $hW $hP 1 $tmpdir/noise.rat

if which matlab > /dev/null ; then
    echo "Perform tests on MATLAB bindings"

    cat <<EOF > $tmpdir/test.m
noise = sarread('$tmpdir/noise.rat');
mire = sarread('$tmpdir/mire.rat');
mire_nlsar_cli = sarread('$tmpdir/mire_nlsar_cli.rat');
mire_gausscar = sargausscar(mire, $hG);
mire_nlsar = sarnlsar(mire, $L, $hW, $hP, 1, noise);
diff = max(abs(mire_nlsar_cli(:) - mire_nlsar(:)));
fprintf('Max difference: %f\n', diff);
disp('Press a key to continue');
pause;
figure;
subplot(1,3,1);
sarshow(mire);
subplot(1,3,2);
sarshow(mire_gausscar);
subplot(1,3,3);
sarshow(mire_nlsar);
sarwrite(mire_gausscar, '$tmpdir/mire_gausscar_matlab.rat');
sarwrite(mire_nlsar, '$tmpdir/mire_nlsar_matlab.rat');
disp('Press a key to continue');
pause;
exit;
EOF

    cd $tmpdir
    matlab -nodesktop -nosplash -r test
    cd -

fi

sarshow  $tmpdir/mire.rat
sarshow  $tmpdir/mire_gausscar_cli.rat
sarshow  $tmpdir/mire_nlsar_cli.rat

rm -rf $tmpdir
