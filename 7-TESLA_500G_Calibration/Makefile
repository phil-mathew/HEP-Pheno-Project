gen%: gen%.cc
	g++ -O $@.cc -o $@ \
	-I$(HOME)/software/pythia8313/include `root-config --cflags` \
	-lpythia8 -L$(HOME)/software/pythia8313/lib `root-config --glibs` \
	-I$(HOME)/software/fjcore-3.4.3/ \
	`$(HOME)/software/fastjet-install/bin/fastjet-config --cxxflags --libs --plugins`
	./$@
	rm -f $@

cut%: cut%.cc
	g++ -O $@.cc -o $@ \
	-I$(HOME)/software/pythia8313/include `root-config --cflags` \
	-lpythia8 -L$(HOME)/software/pythia8313/lib `root-config --glibs` \
	-I$(HOME)/software/fjcore-3.4.3/ \
	`$(HOME)/software/fastjet-install/bin/fastjet-config --cxxflags --libs --plugins`
	./$@
	rm -f $@