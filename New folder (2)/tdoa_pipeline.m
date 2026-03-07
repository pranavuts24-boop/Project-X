#include <stdint.h>
#include <limits.h>

int cross_correlate_preamble(
        const int16_t *signal_mag,
        int signal_len,
        const int16_t *preamble,
        int preamble_len)
{
    int best_lag = -1;
    int64_t max_corr = LLONG_MIN;

    for(int lag = 0; lag <= signal_len - preamble_len; lag++)
    {
        int64_t corr = 0;

        for(int j = 0; j < preamble_len; j++)
        {
            corr += (int64_t)signal_mag[lag + j] * preamble[j];
        }

        if(corr > max_corr)
        {
            max_corr = corr;
            best_lag = lag;
        }
    }

    return best_lag;
}