CXX=g++
CXXFLAGS=-std=c++17 -O0 -g

VG=/mnt/compgen/inhouse/src/vg

INCLUDES= \
	-I$(VG)/deps/gbwtgraph/include \
	-I$(VG)/deps/gbwt/include \
	-I$(VG)/deps/sdsl-lite/include \
	-I$(VG)/deps/libhandlegraph/src/include \
	-I$(VG)/deps/libvgio/include

LIBS= \
	-L$(VG)/lib \
	-L$(VG)/deps/sdsl-lite/lib \
	-L$(VG)/deps/libvgio/build-vg \
	-lgbwtgraph -lhandlegraph -lvgio -lgbwt -lsdsl -lz -lpthread

dummy_index: main.cpp
	$(CXX) $(CXXFLAGS) $< $(INCLUDES) $(LIBS) -o $@

clean:
	@rm -f dummy_index
