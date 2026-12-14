package sgp4

import (
	"testing"
	"time"
)

// The same instant in different time zones must give the same look angle.
func TestGetLookAngleTimeZone(t *testing.T) {
	sv := &StateVector{X: 7000}
	loc := &Location{Latitude: 52.218473, Longitude: 4.419910}
	at := time.Date(2026, 12, 31, 23, 30, 0, 0, time.UTC)

	want, err := sv.GetLookAngle(loc, at)
	if err != nil {
		t.Fatal(err)
	}
	// CET is already in the next year, EST is not
	for _, zone := range []*time.Location{time.FixedZone("CET", 3600), time.FixedZone("EST", -5*3600)} {
		got, err := sv.GetLookAngle(loc, at.In(zone))
		if err != nil {
			t.Fatal(err)
		}
		if got.LookAngles != want.LookAngles {
			t.Errorf("%s: %+v, in UTC %+v", zone, got.LookAngles, want.LookAngles)
		}
	}
}
