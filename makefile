# Variables
OBJ = PB.o
CC = cc
CFLAGS = -O2 -I/nfs/zeal_nas/home_mount/cduan/fftw/fftw-3.3.10/include \
         -I/timeshift/snapshots/2023-09-29_07-48-55/localhost/usr/include
LDFLAGS = -L/nfs/zeal_nas/home_mount/cduan/fftw/fftw-3.3.10/lib -lfftw3 \
          -L/timeshift/snapshots/2023-09-29_07-48-55/localhost/usr/lib -lgsl -lgslcblas -lm
TARGET = PB

# Default target
$(TARGET): $(OBJ)
	$(CC) $(CFLAGS) $(OBJ) -o $(TARGET) $(LDFLAGS)

# Rule to compile object file
PB.o: PB.c
	$(CC) $(CFLAGS) -c PB.c

# Clean target to remove build files
clean:
	rm -f $(OBJ) $(TARGET)
