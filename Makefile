CC = gcc
CFLAGS = -Wall -Wextra -O3 -flto -Iinclude
LDFLAGS = -flto
PGO_GEN_CFLAGS = -Wall -Wextra -O3 -flto -fprofile-generate -Iinclude
PGO_GEN_LDFLAGS = -flto -fprofile-generate
PGO_USE_CFLAGS = -Wall -Wextra -O3 -flto -fprofile-use -fprofile-correction -Iinclude
PGO_USE_LDFLAGS = -flto -fprofile-use -fprofile-correction

SRC = src/main.c src/loader.c src/sampling.c src/algorithm.c src/promotion.c src/heap.c src/score_update.c src/landmark.c src/kmv_profile.c src/kmv_grid.c
OBJ = $(SRC:.c=.o)
TARGET = main.exe

all: $(TARGET)

$(TARGET): $(OBJ)
	$(CC) $(OBJ) $(LDFLAGS) -o $(TARGET) -lm

src/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

pgo-generate: clean clean-profile
	$(MAKE) CFLAGS="$(PGO_GEN_CFLAGS)" LDFLAGS="$(PGO_GEN_LDFLAGS)" all

pgo-use: clean
	$(MAKE) CFLAGS="$(PGO_USE_CFLAGS)" LDFLAGS="$(PGO_USE_LDFLAGS)" all

clean-profile:
	rm -f src/*.gcda src/*.gcno

clean:
	rm -f src/*.o main.exe
