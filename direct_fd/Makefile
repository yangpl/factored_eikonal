.PHONY: clean all
CFLAGS = -Wall -Wextra -Wpedantic -O2 -g
TGT = main
SRC = $(wildcard *.c)
OBJ = $(SRC:.c=.o)
LIB = -lm

all: $(TGT)

$(TGT): $(OBJ)
	gcc $(CFLAGS) $(OBJ) -o $@ $(LIB)

%.o: %.c
	gcc $(CFLAGS) -c $< -o $@ $(LIB)

clean:
	rm -f *.o main *.bin *.eps *.txt
