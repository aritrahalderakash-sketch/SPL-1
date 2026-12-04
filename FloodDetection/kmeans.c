#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define K 2
#define MAX_ITER 100

typedef struct {
double ndwi;
double ndvi;
} Pixel;

typedef struct {
double ndwi;
double ndvi;
} Centroid;

double distance(Pixel p, Centroid c) {
double a = p.ndwi - c.ndwi;
double b = p.ndvi - c.ndvi;

return sqrt(a * a + b * b);
}

int main() {
int n;

printf("Enter number of pixels: ");
scanf("%d", &n);

if (n < K) {
printf("At least 2 pixels are required.\n");
return 1;
}

Pixel *pixels = malloc(n * sizeof(Pixel));
int *cluster = malloc(n * sizeof(int));

if (pixels == NULL || cluster == NULL) {
printf("Memory allocation failed.\n");
free(pixels);
free(cluster);
return 1;
}

printf("Enter NDWI and NDVI values:\n");

for (int i = 0; i < n; i++) {
scanf("%lf %lf", &pixels[i].ndwi, &pixels[i].ndvi);
}

Centroid centroids[K];

centroids[0].ndwi = pixels[0].ndwi;
centroids[0].ndvi = pixels[0].ndvi;

centroids[1].ndwi = pixels[n - 1].ndwi;
centroids[1].ndvi = pixels[n - 1].ndvi;

for (int iter = 0; iter < MAX_ITER; iter++) {
int changed = 0;

for (int i = 0; i < n; i++) {
double d0 = distance(pixels[i], centroids[0]);
double d1 = distance(pixels[i], centroids[1]);

int newCluster = (d0 <= d1) ? 0 : 1;

if (iter == 0 || cluster[i] != newCluster) {
changed = 1;
}

cluster[i] = newCluster;
}

double sumNDWI[K] = {0};
double sumNDVI[K] = {0};
int count[K] = {0};

for (int i = 0; i < n; i++) {
int c = cluster[i];

sumNDWI[c] += pixels[i].ndwi;
sumNDVI[c] += pixels[i].ndvi;
count[c]++;
}

for (int c = 0; c < K; c++) {
if (count[c] > 0) {
centroids[c].ndwi = sumNDWI[c] / count[c];
centroids[c].ndvi = sumNDVI[c] / count[c];
}
}

if (!changed) {
break;
}
}

printf("\nK-Means Clustering Result:\n");

for (int c = 0; c < K; c++) {
printf("\nCluster %d:\n", c + 1);
printf("Centroid NDWI: %.4f\n", centroids[c].ndwi);
printf("Centroid NDVI: %.4f\n", centroids[c].ndvi);
printf("Pixels: ");

for (int i = 0; i < n; i++) {
if (cluster[i] == c) {
printf("%d ", i + 1);
}
}

printf("\n");
}

free(pixels);
free(cluster);

return 0;
}