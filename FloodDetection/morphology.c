
#include <stdio.h>
#include <stdint.h>

#define ROWS 7
#define COLS 7
#define WATER 1
#define NON_WATER 0
#define NODATA 255

void printMap(const char *title, uint8_t map[ROWS][COLS])
{
printf("\n%s\n", title);

for (int i = 0; i < ROWS; i++)
{
for (int j = 0; j < COLS; j++)
{
if (map[i][j] == NODATA)
printf("X ");
else
printf("%d ", map[i][j]);
}
printf("\n");
}
}

void erosion(uint8_t input[ROWS][COLS],
uint8_t output[ROWS][COLS])
{
for (int i = 0; i < ROWS; i++)
{
for (int j = 0; j < COLS; j++)
{
if (input[i][j] == NODATA)
{
output[i][j] = NODATA;
continue;
}

int keep = 1;

for (int r = -1; r <= 1; r++)
{
for (int c = -1; c <= 1; c++)
{
int nr = i + r;
int nc = j + c;

if (nr < 0 || nr >= ROWS ||
nc < 0 || nc >= COLS)
{
keep = 0;
continue;
}

if (input[nr][nc] == NON_WATER)
keep = 0;
}
}

output[i][j] = keep ? WATER : NON_WATER;
}
}
}

void dilation(uint8_t input[ROWS][COLS],
uint8_t output[ROWS][COLS])
{
for (int i = 0; i < ROWS; i++)
{
for (int j = 0; j < COLS; j++)
{
if (input[i][j] == NODATA)
{
output[i][j] = NODATA;
continue;
}

int found = 0;

for (int r = -1; r <= 1; r++)
{
for (int c = -1; c <= 1; c++)
{
int nr = i + r;
int nc = j + c;

if (nr < 0 || nr >= ROWS ||
nc < 0 || nc >= COLS)
continue;

if (input[nr][nc] == WATER)
found = 1;
}
}

output[i][j] = found ? WATER : NON_WATER;
}
}
}

void opening(uint8_t input[ROWS][COLS],
uint8_t output[ROWS][COLS])
{
uint8_t temp[ROWS][COLS];

erosion(input, temp);
dilation(temp, output);
}

void closing(uint8_t input[ROWS][COLS],
uint8_t output[ROWS][COLS])
{
uint8_t temp[ROWS][COLS];

dilation(input, temp);
erosion(temp, output);
}

int main()
{
uint8_t waterMap[ROWS][COLS] =
{
{0, 0, 0, 0, 0, 0, 0},
{0, 0, 1, 1, 1, 0, 0},
{0, 1, 1, 1, 1, 1, 0},
{0, 1, 1, 1, 1, 1, 0},
{0, 0, 1, 1, 1, 0, 0},
{0, 0, 0, 0, 0, 0, 0},
{0, 0, 0, 0, 0, 0, 0}
};

uint8_t erosionMap[ROWS][COLS];
uint8_t dilationMap[ROWS][COLS];
uint8_t openingMap[ROWS][COLS];
uint8_t closingMap[ROWS][COLS];

printf("MORPHOLOGICAL OPERATIONS DEMONSTRATION\n");

printMap("Original Water Map:", waterMap);

erosion(waterMap, erosionMap);
printMap("1. EROSION:", erosionMap);

dilation(waterMap, dilationMap);
printMap("2. DILATION:", dilationMap);

opening(waterMap, openingMap);
printMap("3. OPENING (Erosion + Dilation):", openingMap);

closing(waterMap, closingMap);
printMap("4. CLOSING (Dilation + Erosion):", closingMap);

printf("\nMorphological Operations Completed!\n");

return 0;
}
