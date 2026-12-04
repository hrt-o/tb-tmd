FC = gfortran
FFLAGS = -O3

# Linux / Windows (MSYS2) / macOS
LIBS = -llapack -lblas

# macOS
# LIBS = -framework Accelerate

TARGET = nn.out
SRC = liu2013_nn.f90

.PHONY: all run clean

all: $(TARGET)
	./$(TARGET)

$(TARGET): $(SRC) Makefile
	$(FC) $(FFLAGS) $(SRC) -o $(TARGET) $(LIBS)

run: $(TARGET)
	./$(TARGET)

clean:
	rm -f $(TARGET)