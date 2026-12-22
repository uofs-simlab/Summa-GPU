"""Gregorian hourly windows, with inclusive endpoints and CF time decoding."""
from datetime import datetime, timedelta, timezone
import re


def parse_time(text):
    value=datetime.fromisoformat(text.strip().replace(' UTC','+00:00').replace('Z','+00:00'))
    if value.tzinfo:value=value.astimezone(timezone.utc).replace(tzinfo=None)
    return value


def window(start,end):
    first,last=parse_time(start),parse_time(end)
    if any((x.minute,x.second,x.microsecond)!=(0,0,0) for x in (first,last)) or last<first:
        raise ValueError('Expected ordered whole-hour start/end timestamps')
    return first,last,int((last-first).total_seconds()/3600)+1


def cf_time(value,units):
    match=re.fullmatch(r'(seconds|hours|days|minutes) since (.+)',units.strip())
    if not match:raise ValueError('Unsupported CF time units: '+units)
    return parse_time(match[2])+timedelta(seconds=float(value)*dict(seconds=1,hours=3600,days=86400,minutes=60)[match[1]])


def assert_hourly(times,units,calendar='standard'):
    if calendar.lower() not in ('standard','gregorian','proleptic_gregorian'):
        raise ValueError('Unsupported calendar: '+calendar)
    if not times:raise ValueError('Empty time axis')
    dates=[cf_time(x,units) for x in times]
    if any(abs((b-a).total_seconds()-3600)>1e-3 for a,b in zip(dates,dates[1:])):
        raise ValueError('Forcing has a non-hourly interval or a missing/duplicate record')
    return dates[0],dates[-1]
