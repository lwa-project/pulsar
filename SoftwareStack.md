# The LWA Pulsar Stack

Pulsar data reduction software (and versions) currently available on the LWA Users Computing Facility ([LWA Memo #193](http://www.phys.unm.edu/~lwa/memos/memo/lwa0193d.pdf)).  This is in addition to the [LWA Software Library](https://fornax.phys.unm.edu/lwa/trac/) and the [pulsar extension](https://github.com/lwa-project/pulsar/).

## TEMPO
http://tempo.sourceforge.net/
```
git clone git://git.code.sf.net/p/tempo/tempo
git checkout 61c8011b0477f005dd4f05ad037fae83c51eafb4
grep -q ' OV$' obsys.dat || echo '-2409248.281179 -4477888.716982 3839328.142499 1  OVRO                -  OV' | sudo tee -a obsys.dat
./prepare
./configure
make
sudo make install
```

## PRESTO
https://www.cv.nrao.edu/~sransom/presto/
```
git clone https://github.com/scottransom/presto.git
git checkout v4.0
grep -q '"ovro"' src/misc_utils.c || sed -i '/strcpy(outname, "LWA1");/a\    } else if (strcmp(scope, "ovro") == 0) {\n        strcpy(obscode, "OV");\n        strcpy(outname, "OVRO");' src/misc_utils.c
sed -i 's/plot=True/plot=False/' python/presto/rfifind.py
sed -i 's|^presto_library_dirs = \[\]|presto_library_dirs = ["/usr/local/presto/lib"]|' setup.py
export PRESTO=/usr/local/presto PGPLOT_DIR=/usr/lib
cd src
make
```

## psrfits_utils
```
git clone https://github.com/lwa-project/psrfits_utils.git
git checkout 2d8b76549fcddfd82378521d7f24e2646836e364
./prepare
./configure --with-python-sys-prefix
make
sudo make install
```

## PSRCAT
https://www.atnf.csiro.au/research/pulsar/psrcat/
```
wget https://www.atnf.csiro.au/research/pulsar/psrcat/downloads/psrcat_pkg.tar.gz
tar xzvf psrcat_pkg.tar.gz
mv psrcat_tar psrcat
chmod +x makeit
./makeit
sudo cp psrcat /usr/local/bin/
```

## PSRCHIVE
http://psrchive.sourceforge.net/
```
git clone git://git.code.sf.net/p/psrchive/code
git checkout caa9618401000d3a1e1eab434faed0e762d75cd0
git submodule update --init --recursive
unset TEMPO2
./bootstrap
./configure --enable-shared --disable-tempo2 --with-psrcat=/usr/local/psrcat/
make
sudo make install
```

## DSPSR
http://dspsr.sourceforge.net/
```
git checkout 411c16da1ea5bdec081dcf903100a100be208500
unset TEMPO2
grep -qw fits config/backends.default || sed -e 's/\(lwa \)*mwa/lwa fits mwa/' -e 's/ s2 / /' -i config/backends.default
rm -f backends.list
sed -i 's/get_value (rm, "DM");/get_value (rm, "RM", false);/' Signal/Pulsar/LoadToFold1.C
./bootstrap
./configure --enable-shared --with-cuda-dir=/usr/local/cuda --with-cuda-include-dir=/usr/local/cuda/include --with-cuda-lib-dir=/usr/local/cuda/lib64
make
cd python
make clean
make
cd ..
make
sudo make install
```
