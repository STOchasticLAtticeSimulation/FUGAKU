MODEL = STOLAS
FUNC = functions

CXX := g++

# CXXFLAGS := -std=c++26 -O3 -Xpreprocessor -fopenmp -march=native -ffast-math -flto -funroll-loops
# CPPFLAGS := -I/opt/homebrew/opt/libomp/include -isystem -I/opt/homebrew/opt/boost/include

CXXFLAGS := -std=c++26 -O3 -Xpreprocessor -fopenmp -march=native \
            -ffast-math -flto -funroll-loops
CPPFLAGS := -I/opt/homebrew/opt/libomp/include -isystem /opt/homebrew/opt/boost/include

LDFLAGS := -L/opt/homebrew/opt/libomp/lib
LDLIBS := -lfftw3_threads -lfftw3 -lm -lomp

all: $(MODEL) $(FUNC)

$(MODEL): $(MODEL).o
	$(CXX) $(LDFLAGS) -o $@ $^ $(LDLIBS)

$(FUNC): $(FUNC).o
	$(CXX) $(LDFLAGS) -o $@ $^ $(LDLIBS)

$(MODEL).o: src/array_op.hpp STOLAS.hpp parameters.hpp model.hpp src/fft.hpp src/noise_bias.hpp src/noise_sparse.hpp src/zoom.hpp src/laplacian.hpp src/output.hpp src/local.hpp
$(FUNC).o: src/array_op.hpp STOLAS.hpp parameters.hpp model.hpp src/fft.hpp src/noise_bias.hpp src/noise_sparse.hpp src/zoom.hpp src/laplacian.hpp src/output.hpp src/local.hpp


clean:
	$(RM) *.o
	$(RM) $(SOURCE)/*.o
	$(RM) $(MODEL)
	$(RM) $(FUNC)
