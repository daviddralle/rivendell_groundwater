"""Checks on the September 1 endpoint, storage changes, and drainage rates.

Run after 07 and 08: python 09_september_flow_checks.py
(1) How closely September 1 flow tracks the annual minimum over the 35-year
    record, and when the minimum occurs.
(2) Runoff between September 1 and the annual minimum in the eight recession
    years, as a depth and as a fraction of start-to-September runoff.
(3) Storage change and elapsed days between the seasonal peak and the final
    detected response, and storage loss minus runoff, for the same years.
(4) Summer 2025 storage loss from the arithmetic mean of the seven well
    declines, for comparison with the fitted quadratic profile (notebook 03).
(5) Days to lose the first 26 mm of storage below 200 mm and below 100 mm,
    and the slope of log runoff on storage, for each recession year.
(6) Variability of annual precipitation in WY2009-2016, the years of the
    Dralle et al. (2018) water balance.
Writes Data/september_flow_checks.csv and Data/september_flow_checks_annual.csv.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
DATA = ROOT/'Data'
q = pd.read_csv(DATA/'elder_creek_clean.csv',index_col=0,parse_dates=True).flow_mm_day
if q.index.tz is not None:
    q.index = q.index.tz_localize(None)
lf = pd.read_csv(DATA/'low_flow_timing_carryover_values.csv',index_col=0,parse_dates=['Minimum_Date'])
rec = pd.read_csv(DATA/'recession_reporting_values.csv',index_col=0,parse_dates=['start_date','peak_date'])

# (1) September 1 flow against the annual minimum, WY1991-2025
ratio = lf.Q_September_mm_day/lf.Minimum_Runoff_mm_day
doy = lf.Minimum_Date.dt.dayofyear
summary = dict(
    n_years=len(lf),
    r_log_QSep_vs_log_Qmin=np.corrcoef(lf.ln_Q_September,lf.ln_Q_min)[0,1],
    QSep_over_Qmin_median=ratio.median(),QSep_over_Qmin_min=ratio.min(),QSep_over_Qmin_max=ratio.max(),
    minimum_date_median=(pd.Timestamp(2001,1,1)+pd.Timedelta(days=int(doy.median())-1)).strftime('%b %d'),
    minimum_date_q25=(pd.Timestamp(2001,1,1)+pd.Timedelta(days=int(doy.quantile(.25))-1)).strftime('%b %d'),
    minimum_date_q75=(pd.Timestamp(2001,1,1)+pd.Timedelta(days=int(doy.quantile(.75))-1)).strftime('%b %d'),
    years_minimum_after_Sep1=int((doy > pd.Timestamp(2001,9,1).dayofyear).sum()))

# (2), (3) the eight recession years
rows = []
for wy,r in rec.iterrows():
    tmin = lf.Minimum_Date[wy]
    after = q.loc[pd.Timestamp(wy,9,2):tmin].sum() if tmin > pd.Timestamp(wy,9,1) else 0.0
    rows.append(dict(WY=wy,minimum_date=tmin.date(),runoff_Sep1_to_minimum_mm=after,
        fraction_of_start_to_Sep_runoff=after/r.runoff_to_September_mm,
        peak_to_start_storage_change_mm=r.S_peak_mm-r.S_start_mm,
        peak_to_start_days=(r.start_date-r.peak_date).days,
        storage_loss_minus_runoff_mm=r.storage_loss_mm-r.runoff_to_September_mm,
        excess_fraction_of_storage_loss=(r.storage_loss_mm-r.runoff_to_September_mm)/r.storage_loss_mm))
annual = pd.DataFrame(rows).set_index('WY')
summary.update(
    runoff_Sep1_to_minimum_mm_min=annual.runoff_Sep1_to_minimum_mm.min(),
    runoff_Sep1_to_minimum_mm_max=annual.runoff_Sep1_to_minimum_mm.max(),
    fraction_of_V_min=annual.fraction_of_start_to_Sep_runoff.min(),
    fraction_of_V_max=annual.fraction_of_start_to_Sep_runoff.max(),
    S_peak_slope_mm_per_100mm_P=100*np.polyfit(rec.annual_P_mm,rec.S_peak_mm,1)[0],
    P_range_fold=lf.Water_Year_Precip_mm.max()/lf.Water_Year_Precip_mm.min(),
    Qmin_range_fold=lf.Minimum_Runoff_mm_day.max()/lf.Minimum_Runoff_mm_day.min())

# (4) arithmetic mean of the declines at the seven summer-profile wells
SUMMER_WELLS = ['well-1','well-3','well-5','well-6','well-7','well-10','well-15']
gw = pd.read_csv(DATA/'groundwater_hourly_resampled.csv',index_col=0,parse_dates=True)[SUMMER_WELLS]
level = gw.loc['2025-04-02':'2025-09-01'].resample('D').mean()
decline = (level.loc['2025-04-02']-level.loc['2025-09-01']).abs()
assert decline.notna().all()
summary['summer_2025_storage_loss_simple_mean_mm'] = 1000*0.05*decline.mean()

# (5) drainage rates from daily transect storage after each recession start
daily = pd.read_csv(DATA/'recession_daily_storage_flow.csv',parse_dates=['date'])
def days_to_lose(g,top,loss=26):
    s = g.set_index('date').S
    first,last = s.index[s <= top],s.index[s <= top-loss]
    if s.iloc[0] < top or not len(first) or not len(last):
        return np.nan
    return (last[0]-first[0]).days
by_year = daily.groupby('WY')
annual['days_to_lose_26mm_below_200mm'] = pd.Series({y:days_to_lose(g,200) for y,g in by_year})
annual['days_to_lose_26mm_below_100mm'] = pd.Series({y:days_to_lose(g,100) for y,g in by_year})
annual['log_runoff_storage_slope_per_mm'] = pd.Series({y:np.polyfit(g.S,g.log_q,1)[0] for y,g in by_year})

# (6) annual precipitation, WY2009-2016
rain = pd.read_csv(DATA/'site_precip_daily.csv',index_col=0,parse_dates=True).precip_mm
wy_rain = rain.groupby(rain.index.year+(rain.index.month >= 10)).sum().loc[2009:2016]
summary.update(P_WY2009_2016_CV=wy_rain.std(ddof=1)/wy_rain.mean(),
    P_WY2009_2016_range_fold=wy_rain.max()/wy_rain.min())
pd.Series(summary,name='value').rename_axis('quantity').to_csv(DATA/'september_flow_checks.csv')
annual.to_csv(DATA/'september_flow_checks_annual.csv')
pd.set_option('display.width',250)
print(pd.Series(summary).to_string()); print(annual.round(3).to_string())
