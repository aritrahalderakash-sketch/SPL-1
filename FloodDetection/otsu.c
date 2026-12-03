
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define OTSU_BINS 256

double calculateOtsuThreshold(
float data[],
int totalPixels)
{
unsigned long long histogram[OTSU_BINS] = {0};

unsigned long long totalValid = 0;

int occupiedBins = 0;

for (int i = 0; i < totalPixels; i++)
{
if (!isfinite(data[i]))
continue;

double value = data[i];

if (value < -1.0)
value = -1.0;

if (value > 1.0)
value = 1.0;

int bin = (int)((value + 1.0) * OTSU_BINS / 2.0);

if (bin >= OTSU_BINS)
bin = OTSU_BINS - 1;

histogram[bin]++;
totalValid++;
}

if (totalValid == 0)
return NAN;

for (int i = 0; i < OTSU_BINS; i++)
{
if (histogram[i] > 0)
occupiedBins++;
}

if (occupiedBins < 2)
return NAN;

double totalSum = 0.0;

for (int i = 0; i < OTSU_BINS; i++)
totalSum += (double)i * histogram[i];

unsigned long long backgroundWeight = 0;
double backgroundSum = 0.0;

double maximumVariance = -1.0;
int bestThreshold = 0;

for (int t = 0; t < OTSU_BINS - 1; t++)
{
backgroundWeight += histogram[t];

backgroundSum +=
(double)t * histogram[t];

if (backgroundWeight == 0)
continue;

unsigned long long foregroundWeight =
totalValid - backgroundWeight;

if (foregroundWeight == 0)
break;

double backgroundMean =
backgroundSum / backgroundWeight;

double foregroundMean =
(totalSum - backgroundSum) /
foregroundWeight;

double difference =
backgroundMean - foregroundMean;

double variance =
(double)backgroundWeight *
(double)foregroundWeight *
difference * difference;

if (variance > maximumVariance)
{
maximumVariance = variance;
bestThreshold = t;
}
}

return -1.0 +
((double)(bestThreshold + 1) * 2.0 / OTSU_BINS);
}

int main(void)
{
int totalPixels;

printf("Enter number of NDWI values: ");
scanf("%d", &totalPixels);

if (totalPixels <= 0)
{
printf("Invalid number of pixels.\n");
return 1;
}

float *ndwiData =
malloc(totalPixels * sizeof(float));

if (ndwiData == NULL)
{
printf("Memory allocation failed.\n");
return 1;
}

printf("Enter NDWI values:\n");

for (int i = 0; i < totalPixels; i++)
scanf("%f", &ndwiData[i]);

double threshold =
calculateOtsuThreshold(ndwiData, totalPixels);

if (isnan(threshold))
{
printf("Otsu threshold calculation failed.\n");
}
else
{
printf("\nOtsu Thresholding Results\n");
printf("Histogram Bins: %d\n", OTSU_BINS);
printf("Optimal NDWI Threshold: %.6f\n", threshold);
}

free(ndwiData);

return 0;
}
