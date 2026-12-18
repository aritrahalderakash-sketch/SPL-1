#include <stdio.h>
#include <stdlib.h>

#define ROWS 5
#define COLS 5

int otsuMap[ROWS][COLS] = {
{1, 1, 0, 0, 1},
{0, 1, 0, 1, 1},
{0, 0, 0, 0, 0},
{1, 0, 1, 1, 0},
{1, 0, 0, 1, 0}
};

int kmeansMap[ROWS][COLS] = {
{1, 1, 0, 0, 0},
{0, 1, 0, 1, 1},
{0, 0, 0, 0, 0},
{1, 0, 1, 0, 0},
{1, 0, 0, 1, 0}
};

int finalFloodMap[ROWS][COLS];

void createFinalFloodMap() {

int agreementPixels = 0;
int disagreementPixels = 0;
int nonFloodPixels = 0;

for (int i = 0; i < ROWS; i++) {
for (int j = 0; j < COLS; j++) {

if (otsuMap[i][j] == 1 &&
kmeansMap[i][j] == 1) {

finalFloodMap[i][j] = 1;
agreementPixels++;

} else if (otsuMap[i][j] == 1 ||
kmeansMap[i][j] == 1) {

finalFloodMap[i][j] = 2;
disagreementPixels++;

} else {

finalFloodMap[i][j] = 0;
nonFloodPixels++;
}
}
}

printf("\n========== FINAL FLOOD MAP ==========\n");

for (int i = 0; i < ROWS; i++) {
for (int j = 0; j < COLS; j++) {
printf("%2d ", finalFloodMap[i][j]);
}
printf("\n");
}

printf("\n========== FLOOD MAP STATISTICS ==========\n");

printf("Agreement Pixels: %d\n", agreementPixels);
printf("Disagreement Pixels: %d\n", disagreementPixels);
printf("Non-Flood Pixels: %d\n", nonFloodPixels);

printf("Total Flood Candidate Pixels: %d\n",
agreementPixels + disagreementPixels);

printf("\nFinal Flood Map Created Successfully!\n");
}

int main() {

printf("Otsu Water Map:\n");

for (int i = 0; i < ROWS; i++) {
for (int j = 0; j < COLS; j++) {
printf("%2d ", otsuMap[i][j]);
}
printf("\n");
}

printf("\nK-Means Water Map:\n");

for (int i = 0; i < ROWS; i++) {
for (int j = 0; j < COLS; j++) {
printf("%2d ", kmeansMap[i][j]);
}
printf("\n");
}

createFinalFloodMap();

return 0;
}