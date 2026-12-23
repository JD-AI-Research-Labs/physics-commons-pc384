# PC-384 · Thermische optische Verluste messen und unterscheiden

**Beide Teile lokal gelöst und in getrennten KI-Durchgängen auditiert, Stand 2. Dezember 2026.** Für die Schätzung gibt es eine geschlossene optimale Formel. Für die binäre Entscheidung gibt es eine Folge endlicher Optimierungsprobleme, deren obere und untere Schranken mit nachgewiesener Genauigkeit zusammenlaufen. Beides gilt auch dann, wenn ein Empfänger seine nächste Lichteingabe an frühere Ausgaben anpasst. Physics Commons führt [Beitrag #74](https://github.com/OpenRSI-Foundation/physics-commons/issues/74) am 23. Dezember 2026 mit dem Status **Audited**. Für einen abgegrenzten Teil der Aufgabe gibt es inzwischen ein Prüfprogramm. Der Status bezieht sich auf die eingereichte Fassung. [Offizielle Aufgabe](https://openrsi.foundation/openrsi-physics/#commons/p/PC-384) · [Katalog mit dem Wortlaut](https://openrsi.foundation/openrsi-physics/data/commons_founding.json)

## Wie genau lässt sich die Durchlässigkeit schätzen?

Es gibt $n$ Nutzungen, insgesamt im Mittel $N_{\rm tot}$ Signalphotonen, eine bekannte mittlere thermische Besetzung $b>0$ und eine zu schätzende **Intensitätsdurchlässigkeit** $0<\eta<1$. Setzt man $x=N_{\rm tot}/n$, dann ist die größtmögliche Quanten-Fisher-Information

$$
F_{\rm opt} =
\frac{n[(1-\eta)x^2+(1+2\eta b)x+\eta b]}
{\eta(1-\eta)\{1+(1-\eta)[(2b+1)x+b]\}}.
$$

Der Sender bereitet für jede Nutzung ein verschränktes Paar aus Lichtmoden im zweimodigen gequetschten Vakuum vor. Von jedem Paar durchläuft eine Mode den verlustbehafteten Kanal, die andere bleibt beim Empfänger. Eine gleichmäßige Aufteilung des Signalbudgets erreicht die Formel. Auch Rückkopplung oder ein beliebig großer Quantenspeicher können den Wert nicht erhöhen. Die optimale einzelne Sonde war bekannt. Der Beweis verfolgt zusätzlich alle adaptiven Schritte unter dem gemeinsamen Budget. [Schätzbeweis und erreichende Messung](estimation.md) · [Vergleich mit der Primärliteratur](literature.md)

## Wie zuverlässig lassen sich zwei Durchlässigkeiten unterscheiden?

Man wählt endliche Grenzen für die Photonenzahlen, die bei jedem Schritt zugelassen werden, und berechnet den besten adaptiven Empfänger für diese Grenzen. Der Beweis kontrolliert zwei Fehler getrennt: die Änderung der Entscheidungswahrscheinlichkeit durch das Abschneiden und den möglichen zusätzlichen Energieverbrauch in späteren Schritten. Entscheidend ist, das Budget für **jede der beiden Hypothesen** einzuhalten. Der Beweis gibt für jede gewünschte Genauigkeit hinreichende Grenzen an. Die Matrixgröße wächst mit der Zahl der Nutzungen sehr schnell. [Optimierungsproblem, Fehlerschranken und Protokolle](discrimination.md)

Ein Zahlenbeispiel mit **nachgewiesenen Grenzen im vollständigen Zustandsraum** verwendet zwei Nutzungen, eine thermische Besetzung von eins, die Durchlässigkeiten 1/4 und 3/4 sowie ein Gesamtbudget von 1/20.000 Photonen im Mittel. Die kleinstmögliche Fehlerwahrscheinlichkeit liegt zwischen 653151/1960000 und 841/2450, also zwischen rund **33,32 % und 34,33 %**. Diese Schranken folgen bereits aus dem Vergleich mit dem Vakuumversuch. Für höhere Genauigkeit steht das allgemeine Verfahren zur Verfügung.

In einer separaten Modellrechnung mit jeweils höchstens einem Signalphoton und auf eine Anregung begrenzten Ausgabedaten betrug der optimale Fehler rund **23,93 %**. Das ist der numerische Wert des endlichen Modells für die dort angegebenen Parameter. Die unterschiedliche Reichweite der Modellrechnung und der Abschneideschranke ist in der [Prüfausgabe](discrimination_output.txt) vermerkt.

## Prüfungen selbst ausführen

Öffne im Ordner dieses Repositorys ein Terminal. Die erste Prüfung braucht nur Python 3.

```sh
python3 -I verify_qfi.py
```

Die zweite Prüfung benötigt einen Löser für semidefinite Programme. Mit den folgenden Befehlen legst du im temporären Verzeichnis eine eigene Python-Umgebung an, installierst die verwendeten Bibliotheken und startest die Modellrechnungen. Getestet wurde mit Python 3.12.13, CVXPY 1.9.4 und SCS 3.3.2. Ersetze bei Bedarf `python3.12` durch den Pfad zu deinem Python 3.12.

```sh
python3.12 -m venv /tmp/pc384-sdp
/tmp/pc384-sdp/bin/python -m pip install cvxpy==1.9.4 scs==3.3.2
/tmp/pc384-sdp/bin/python -I discriminate.py --self-test
```

Beide Prüfungen enden mit `PASS`. Die erste vergleicht 64 Parametersätze mit exakter Bruchrechnung und 36 Fockraumrechnungen. Die zweite prüft die Kanalmatrix und vergleicht die Optimierung unter anderem mit zwei unabhängig berechneten Entscheidungsfehlern. Der Löser arbeitet mit Gleitkommazahlen, sodass seine letzten Stellen variieren können. Mit `--help` zeigt das Programm, wie man eigene Parameter und Photonengrenzen angibt.

[Prüfung der Fisher-Information](verify_qfi.py) · [Ausgabe](qfi_output.txt) · [Adaptiver SDP-Löser](discriminate.py) · [Ausgabe](discrimination_output.txt) · [Arbeitsprotokoll und Audit](log.md)

Zwei frühere Beiträge untersuchen Spezialfälle der binären Entscheidung. Ihre Ergebnisse und ihr Einreichungsstatus sind im Quellenvergleich dokumentiert. [Issue 24](https://github.com/OpenRSI-Foundation/physics-commons/issues/24) · [Issue 28](https://github.com/OpenRSI-Foundation/physics-commons/issues/28)
