// Motor thrust stand: load cell + HX711 to CSV over serial (115200 baud)
// Library: "HX711" by Bogdan Necula (bogde), from the Library Manager
// Wiring: HX711 VCC-5V, GND-GND, DAT-3, CLK-2. Cell: red E+, black E-, green A+, white A-
//
// Commands (send with Newline):
//   t        tare
//   c500     point 1: 500 g is hanging now
//   d2000    point 2: 2000 g is hanging now, prints the error at point 1
//   m 30     note, copied into the next lines (such as the throttle in %)
//   r        start or stop the CSV lines
//   ?        show the calibration

#include <EEPROM.h>
#include <HX711.h>

const byte DAT = 3, CLK = 2;
const float G = 9.80665;        // m/s2
const float STOP_G = 3000;      // above this the overload stop may touch

HX711 cell;
float perGram = 210;            // counts per gram, replaced by the calibration
long zero = 0;
float w1 = 0; long n1 = 0;      // point 1
bool logging = true;
char note[12] = "0";

long readMean(byte n) {         // mean of n readings
  while (!cell.wait_ready_timeout(1000)) Serial.println(F("# HX711 does not answer, check the wires"));
  return cell.read_average(n);
}

void tare() { zero = readMean(20); Serial.println(F("# tare done")); }

void showCal() {
  Serial.print(F("# counts per gram ")); Serial.println(perGram, 3);
}

void point1(float g) {
  if (g <= 0) return;
  w1 = g; n1 = readMean(30) - zero;
  perGram = n1 / w1;
  showCal();
}

void point2(float g) {
  if (w1 <= 0 || g <= w1) { Serial.println(F("# first c with the small weight, then d with the big one")); return; }
  long n2 = readMean(30) - zero;
  // best line through zero and both points
  perGram = (n1 * w1 + n2 * g) / (w1 * w1 + g * g);
  EEPROM.put(0, perGram);
  showCal();
  Serial.print(F("# error at point 1: ")); Serial.print(100.0 * (n1 / perGram - w1) / w1, 2);
  Serial.print(F(" %, at point 2: ")); Serial.print(100.0 * (n2 / perGram - g) / g, 2); Serial.println(F(" %"));
}

void command() {
  char s[16]; byte n = Serial.readBytesUntil('\n', s, sizeof(s) - 1); s[n] = 0;
  if (n && s[n - 1] == '\r') s[n - 1] = 0;
  switch (s[0]) {
    case 't': tare(); break;
    case 'c': point1(atof(s + 1)); break;
    case 'd': point2(atof(s + 1)); break;
    case 'm': { char *p = s + 1; while (*p == ' ') p++; strncpy(note, p, sizeof(note) - 1); break; }
    case 'r': logging = !logging; break;
    case '?': showCal(); break;
  }
}

void setup() {
  Serial.begin(115200); Serial.setTimeout(50);
  cell.begin(DAT, CLK);
  float saved; EEPROM.get(0, saved);
  if (!isnan(saved) && fabs(saved) > 1 && fabs(saved) < 1e5) perGram = saved;
  Serial.println(F("# thrust stand. Prop off? t = tare, c/d = calibrate, m = note, r = run or stop"));
  tare(); showCal();
  Serial.println(F("time_s,grams,newtons,note"));
}

void loop() {
  if (Serial.available()) command();
  if (!cell.is_ready()) return;          // 10 readings a second (80 with the RATE jumper)
  float g = (cell.read() - zero) / perGram;
  if (!logging) return;
  Serial.print(millis() / 1000.0, 2); Serial.print(',');
  Serial.print(g, 1); Serial.print(',');
  Serial.print(g * G / 1000.0, 3); Serial.print(',');
  Serial.print(note);
  if (fabs(g) > STOP_G) Serial.print(F(",near the stop"));
  Serial.println();
}
