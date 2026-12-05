export CC_USE_MATH = 1

TARGET  = image-test
CLASSES =
SOURCE  = $(TARGET).c $(CLASSES:%=%.c)
OBJECTS = $(TARGET).o $(CLASSES:%=%.o)
HFILES  = $(CLASSES:%=%.h)
OPT     = -O2 -Wall
CFLAGS  = $(OPT) -I.
LDFLAGS = -Ltexgz -ltexgz -Lliblanczos -llanczos -Llibcc -lcc -ljpeg -lz -lm
CCC     = gcc

all: $(TARGET)

$(TARGET): $(OBJECTS) libcc liblanczos texgz
	$(CCC) $(OPT) $(OBJECTS) -o $@ $(LDFLAGS)

.PHONY: libcc liblanczos texgz

libcc:
	$(MAKE) -C libcc

liblanczos:
	$(MAKE) -C liblanczos

texgz:
	$(MAKE) -C texgz

clean:
	rm -f $(OBJECTS) *~ \#*\# $(TARGET)
	$(MAKE) -C libcc clean
	$(MAKE) -C liblanczos clean
	$(MAKE) -C texgz clean
	rm libcc liblanczos texgz

$(OBJECTS): $(HFILES)
