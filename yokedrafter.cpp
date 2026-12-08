// math 2 honors project - denim yoke seam drafter (fully annotated vers)
// khan sabeeh & junduo jiang - prof. kurniawan
// takes 4 bezier control points, calculates arc length + curvature, and exports an svg file

/* (THIS PROGRAM EXPORTS AN SVG ON TO YOUR COMPUTER)
 * TO TEST RUN THIS PROGRAM.
 * 1.) CLICK RUN IN YOUR COMPILER (i used clion)
 * 2.) ENTER 1 OR 2 FOR OUR INPUTTED MEASUREMENTS OR 3 IF YOU HAVE YOUR OWN CONTROL POINTS
 * *2 IF YOU USE 3 YOU WILL NEED TO PLOT A YOKE ON CARTESIAN GRAPH A4 PAPER <- WILL INCLUDE IN SUBMISSION
 * 3.) SEE OUTPUTTED FILE NAME AND FIND THE FILE ON YOUR COMPUTER
 */

#include <iostream>
#include <fstream>  // need this to write out the svg file
#include <iomanip>
#include <cmath>    // for sqrt and fabs
#include <string>

using namespace std;

struct Point2D { // simple 2d point struct to hold x and y together
    double x = 0; // horizontal coord from center back seam
    double y = 0; // vertical coord up from baseline

    Point2D() {} // default constructor when no coords are passed
    Point2D(double _x, double _y) { // constructor to set x and y
        x = _x; // store x
        y = _y; // store y
    }

    Point2D add(Point2D p) { // adds another point vector to this one
        return Point2D(x + p.x, y + p.y); // add xs and ys separately
    }

    Point2D sub(Point2D p) { // subtracts another point from this one to get direction vector
        return Point2D(x - p.x, y - p.y); // subtract xs and ys separately
    }

    Point2D scale(double s) { // multiplies both x and y by a number s
        return Point2D(x * s, y * s); // scale x and y
    }

    double length() { // gets vector length using pythagorean theorem
        return sqrt(x * x + y * y); // sqrt(x^2 + y^2)
    }
};

class YokeCurve { // class that holds the 4 bezier control points and math functions
public: // public so main and exportSVG can use them
    Point2D p0, p1, p2, p3; // the 4 control points (p0/p3 anchors, p1/p2 handles)
    string units; // stores "inches" or "mm"

    YokeCurve(Point2D a, Point2D b, Point2D c, Point2D d, string u) { // constructor to load everything
        p0 = a; // save start anchor
        p1 = b; // save handle 1
        p2 = c; // save handle 2
        p3 = d; // save end anchor
        units = u;
    }

    Point2D evaluate(double t) { // computes r(t) position on curve for t between 0 and 1
        double u = 1.0 - t;
        double b0 = u * u * u; // first bernstein polynomial (1-t)^3
        double b1 = 3.0 * u * u * t; // second bernstein polynomial 3(1-t)^2*t
        double b2 = 3.0 * u * t * t; // third bernstein polynomial 3(1-t)*t^2
        double b3 = t * t * t; // fourth bernstein polynomial t^3

        double x = b0 * p0.x + b1 * p1.x + b2 * p2.x + b3 * p3.x; // weighted sum for x(t)
        double y = b0 * p0.y + b1 * p1.y + b2 * p2.y + b3 * p3.y; // weighted sum for y(t)

/* each point needs to be multiplied by a different polynomial to end up with a curve
 * */

        return Point2D(x, y); // return the point on the curve
    }

    Point2D derivative(double t) { // computes first derivative r'(t) for tangent velocity
        double u = 1.0 - t; // (1 - t) again
        Point2D d0 = p1.sub(p0); // vector from p0 to p1
        Point2D d1 = p2.sub(p1); // vector from p1 to p2
        Point2D d2 = p3.sub(p2); // vector from p2 to p3

        Point2D term0 = d0.scale(3.0 * u * u); // 3(1-t)^2 * (p1-p0)
        Point2D term1 = d1.scale(6.0 * u * t); // 6(1-t)t * (p2-p1)
        Point2D term2 = d2.scale(3.0 * t * t); // 3t^2 * (p3-p2)

        return term0.add(term1).add(term2); // add the 3 terms together for r'(t)
    }

    Point2D secondDerivative(double t) { // computes r''(t) for acceleration / curvature
        double u = 1.0 - t;
        Point2D dd0 = p2.sub(p1.scale(2.0)).add(p0); // second difference p2 - 2*p1 + p0
        Point2D dd1 = p3.sub(p2.scale(2.0)).add(p1); // second difference p3 - 2*p2 + p1

        return dd0.scale(6.0 * u).add(dd1.scale(6.0 * t)); // 6(1-t)*dd0 + 6t*dd1
    }

    double speed(double t) { // computes scalar speed ||r'(t)|| for the arc length integrand
        Point2D v = derivative(t); // get tangent vector at t
        return v.length(); // return sqrt(x'^2 + y'^2)
    }

    double curvature(double t) { // computes curvature k(t) to check for sharp bends
        Point2D d1 = derivative(t); // get first derivative r'(t)
        Point2D d2 = secondDerivative(t); // get second derivative r''(t)
        double sp = d1.length(); // get speed ||r'(t)||
        if (sp < 0.000001) { // check if speed is basically zero
            return 0.0; // return 0 so we dont divide by zero
        }
        double cross = fabs(d1.x * d2.y - d1.y * d2.x); // |x'y'' - y'x''| numerator
        return cross / (sp * sp * sp); // divide by speed^3 per calc 2 curvature formula
    }

    double arcLengthTrapezoid(int N) { // composite trapezoidal rule with N slices (O(h^2))
        double h = 1.0 / N; // step size delta t = 1/N
        double sum = 0.5 * (speed(0.0) + speed(1.0)); // endpoints get half weight
        for (int i = 1; i < N; i++) { // loop through middle points
            double t = i * h; // current t value
            sum = sum + speed(t); // add middle point with weight 1
        }
        return h * sum; // multiply total by h
    }

    double arcLengthSimpson(int N) { // composite simpson's 1/3 rule with N slices (O(h^4))
        if (N % 2 != 0) { // simpson's rule needs an even number of slices
            N = N + 1; // bump N up by 1 if odd
        }
        double h = 1.0 / N; // step size delta t = 1/N
        double sum = speed(0.0) + speed(1.0); // endpoints have weight 1
        for (int i = 1; i < N; i++) { // loop through interior slices
            double t = i * h; // current t value
            if (i % 2 == 1) { // odd indices get weight 4
                sum = sum + 4.0 * speed(t); // add 4 * f(t)
            } else { // even indices get weight 2
                sum = sum + 2.0 * speed(t); // add 2 * f(t)
            }
        }
        return (h / 3.0) * sum; // multiply total by h/3
    }
};

double findMin4(double a, double b, double c, double d) { // simple helper to find smallest of 4 numbers
    double m = a; // start assuming a is smallest
    if (b < m) m = b; // update if b is smaller
    if (c < m) m = c; // update if c is smaller
    if (d < m) m = d; // update if d is smaller
    return m; // return smallest value
}

double findMax4(double a, double b, double c, double d) { // simple helper to find largest of 4 numbers
    double m = a; // start assuming a is largest
    if (b > m) m = b; // update if b is larger
    if (c > m) m = c; // update if c is larger
    if (d > m) m = d; // update if d is larger
    return m; // return largest value
}
/* findmin and findmax are needed for exportsvg()
 * determine outer boundaries so program knows how much space it needs
 * */

double flipY(double y, double minY, double maxY, double padTop, double padBottom) { // flips math y-up to svg y-down
    return (maxY + padTop) - (y - (minY - padBottom)); // mirrors y inside the svg box
}

bool exportSVG(YokeCurve curve, string filename, double length) { // saves the curve to an svg file
    ofstream out(filename); // open output file stream
    if (!out.is_open()) { // check if file failed to open
        cout << "error: could not open " << filename << " to save svg\n"; // print error
        return false; // failure
    }

    double minX = findMin4(curve.p0.x, curve.p1.x, curve.p2.x, curve.p3.x); // leftmost x of all 4 points
    double maxX = findMax4(curve.p0.x, curve.p1.x, curve.p2.x, curve.p3.x); // rightmost x of all 4 points
    double minY = findMin4(curve.p0.y, curve.p1.y, curve.p2.y, curve.p3.y); // lowest y of all 4 points
    double maxY = findMax4(curve.p0.y, curve.p1.y, curve.p2.y, curve.p3.y); // highest y of all 4 points

    double padX = (maxX - minX) * 0.25; // left/right margin padding
    double padTop = (maxY - minY) * 0.65; // extra top padding for the title text
    double padBottom = (maxY - minY) * 0.45; // bottom padding for P3 label
    if (padX < 1.5) padX = 1.5; // minimum horizontal padding for inch scale
    if (padTop < 1.5) padTop = 1.5; // minimum top padding
    if (padBottom < 1.0) padBottom = 1.0; // minimum bottom padding

    double viewX = minX - padX; // svg viewBox left edge
    double viewY = minY - padBottom; // svg viewBox top edge
    double viewW = (maxX - minX) + 2.0 * padX; // total viewBox width
    double viewH = (maxY - minY) + padTop + padBottom; // total viewBox height

    double strokeMain = viewW * 0.007; // curve line thickness scaled to viewBox
    double strokeDash = viewW * 0.0025; // handle guideline thickness
    double rAnchor = viewW * 0.015; // red anchor dot radius
    double rHandle = viewW * 0.011; // blue handle dot radius
    double fontLabel = viewW * 0.026; // point label font size
    double fontTitle = viewW * 0.032; // title font size

    double y0 = flipY(curve.p0.y, minY, maxY, padTop, padBottom); // flipped svg y for p0
    double y1 = flipY(curve.p1.y, minY, maxY, padTop, padBottom); // flipped svg y for p1
    double y2 = flipY(curve.p2.y, minY, maxY, padTop, padBottom); // flipped svg y for p2
    double y3 = flipY(curve.p3.y, minY, maxY, padTop, padBottom); // flipped svg y for p3

    out << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"; // xml header required by svg
    out << "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"" // open svg tag with viewBox
        << viewX << " " << viewY << " " << viewW << " " << viewH // write viewBox bounds
        << "\" width=\"800\" height=\"400\">\n"; // set display pixel size 800x400

    out << "  <rect x=\"" << viewX << "\" y=\"" << viewY // draw background rectangle
        << "\" width=\"" << viewW << "\" height=\"" << viewH // match viewBox size
        << "\" fill=\"#fafafa\" stroke=\"#cbd5e1\" stroke-width=\"" << strokeDash << "\"/>\n"; // light gray fill and border

    out << "  <line x1=\"" << curve.p0.x << "\" y1=\"" << y0 // draw line from p0 to p1 handle
        << "\" x2=\"" << curve.p1.x << "\" y2=\"" << y1 // end at p1
        << "\" stroke=\"#94a3b8\" stroke-width=\"" << strokeDash << "\"/>\n"; // gray color
    out << "  <line x1=\"" << curve.p3.x << "\" y1=\"" << y3 // draw line from p3 to p2 handle
        << "\" x2=\"" << curve.p2.x << "\" y2=\"" << y2 // end at p2
        << "\" stroke=\"#94a3b8\" stroke-width=\"" << strokeDash << "\"/>\n"; // gray color

    out << "  <path d=\"M " << curve.p0.x << " " << y0 // start svg path at p0
        << " C " << curve.p1.x << " " << y1 // cubic bezier C command with handle 1
        << ", " << curve.p2.x << " " << y2 // handle 2
        << ", " << curve.p3.x << " " << y3 // end anchor p3
        << "\" fill=\"none\" stroke=\"#0f172a\" stroke-width=\"" << strokeMain // dark navy curve stroke
        << "\" stroke-linecap=\"round\"/>\n"; // rounded line ends

    out << "  <circle cx=\"" << curve.p0.x << "\" cy=\"" << y0 << "\" r=\"" << rAnchor << "\" fill=\"#dc2626\"/>\n"; // red dot at p0
    out << "  <circle cx=\"" << curve.p3.x << "\" cy=\"" << y3 << "\" r=\"" << rAnchor << "\" fill=\"#dc2626\"/>\n"; // red dot at p3
    out << "  <circle cx=\"" << curve.p1.x << "\" cy=\"" << y1 << "\" r=\"" << rHandle << "\" fill=\"#2563eb\"/>\n"; // blue dot at p1
    out << "  <circle cx=\"" << curve.p2.x << "\" cy=\"" << y2 << "\" r=\"" << rHandle << "\" fill=\"#2563eb\"/>\n"; // blue dot at p2

    out << "  <text x=\"" << (curve.p0.x + rAnchor * 1.5) << "\" y=\"" << (y0 - rAnchor * 1.2) // position p0 label
        << "\" font-family=\"sans-serif\" font-size=\"" << fontLabel // set font
        << "\" font-weight=\"bold\" fill=\"#dc2626\">P0 (Center-Back)</text>\n"; // write p0 text
    out << "  <text x=\"" << (curve.p3.x - rAnchor * 1.5) << "\" y=\"" << (y3 + fontLabel * 1.4) // position p3 label
        << "\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"" << fontLabel // right-align so it doesnt clip
        << "\" font-weight=\"bold\" fill=\"#dc2626\">P3 (Side-Seam)</text>\n"; // write p3 text

    out << "  <text x=\"" << (viewX + padX * 0.4) << "\" y=\"" << (viewY + fontTitle * 1.4) // position title at top left
        << "\" font-family=\"sans-serif\" font-size=\"" << fontTitle // set title font size
        << "\" font-weight=\"bold\" fill=\"#0f172a\">Denim Yoke Seam (Arc Length: " // write title text
        << fixed << setprecision(3) << length << " " << curve.units << ")</text>\n"; // include arc length and units

    out << "</svg>\n"; // close svg tag
    out.close();
    return true;
}

int main() { // program starts here
    cout << "Denim Yoke Seam Drafter - Math 2 Honors\n"; // print title
    cout << "Khan Sabeeh & Junduo Jiang (Prof. Kurniawan)\n"; // print authors and mentor
    cout << "-------------------------------------------\n\n"; // print divider

    Point2D p0, p1, p2, p3; // declare the 4 control points
    string units = "inches"; // default unit string
    int choice = 1; // menu choice variable

    cout << "Use default size 30 yoke coordinates (1 = inches, 2 = mm, 3 = custom): "; // ask user for input mode
    cin >> choice; // read user choice

    if (choice == 2) { // option 2: preset mm coords
        units = "mm"; // set units to mm
        p0 = Point2D(0.00, 107.95); // size 30 p0 in mm
        p1 = Point2D(69.85, 101.60); // size 30 p1 in mm
        p2 = Point2D(146.05, 86.36); // size 30 p2 in mm
        p3 = Point2D(203.20, 63.50); // size 30 p3 in mm
    } else if (choice == 3) { // option 3: custom user coordinates
        cout << "Enter units (inches or mm): "; // ask for units
        cin >> units; // read units
        cout << "Enter P0 (x y): "; // prompt for p0
        cin >> p0.x >> p0.y; // read p0
        cout << "Enter P1 (x y): "; // prompt for p1
        cin >> p1.x >> p1.y; // read p1
        cout << "Enter P2 (x y): "; // prompt for p2
        cin >> p2.x >> p2.y; // read p2
        cout << "Enter P3 (x y): "; // prompt for p3
        cin >> p3.x >> p3.y; // read p3
    } else { // default option 1: preset inches coords
        units = "inches"; // set units to inches
        p0 = Point2D(0.00, 4.25); // size 30 p0 in inches
        p1 = Point2D(2.75, 4.00); // size 30 p1 in inches
        p2 = Point2D(5.75, 3.40); // size 30 p2 in inches
        p3 = Point2D(8.00, 2.50); // size 30 p3 in inches
    }

    YokeCurve yoke(p0, p1, p2, p3, units); // create curve object with the loaded points

    cout << "\nControl Points (" << units << "):\n"; // print header for points
    cout << "  P0: (" << p0.x << ", " << p0.y << ")\n"; // print p0
    cout << "  P1: (" << p1.x << ", " << p1.y << ")\n"; // print p1
    cout << "  P2: (" << p2.x << ", " << p2.y << ")\n"; // print p2
    cout << "  P3: (" << p3.x << ", " << p3.y << ")\n"; // print p3

    cout << "\nArc Length Numerical Integration:\n"; // print header for integration results
    int slices[4] = {4, 10, 20, 100}; // array of N values to test convergence
    cout << fixed << setprecision(6); // show 6 decimal places for convergence check
    for (int i = 0; i < 4; i++) { // loop through the 4 slice counts
        int n = slices[i]; // get current N
        double lt = yoke.arcLengthTrapezoid(n); // compute trapezoid length
        double ls = yoke.arcLengthSimpson(n); // compute simpson length
        cout << "  N = " << setw(3) << n // print N
             << " | Trapezoid = " << lt << " " << units // print trapezoid result
             << " | Simpson = " << ls << " " << units << "\n"; // print simpson result
    }

    double finalLength = yoke.arcLengthSimpson(100); // use Simpson N=100 as final length
    cout << "\nFinal Arc Length (Simpson N=100): " << setprecision(4) << finalLength << " " << units; // print final length
    if (units == "inches") { // check if input was inches
        cout << " (" << (finalLength * 25.4) << " mm)\n"; // also print mm conversion
    } else { // otherwise input was mm
        cout << " (" << (finalLength / 25.4) << " inches)\n"; // also print inches conversion
    }

    cout << "\nSampled Curve Points & Curvature:\n"; // print table header
    cout << "   t       x          y       curvature\n"; // column labels
    for (int i = 0; i <= 10; i++) { // loop t from 0.0 to 1.0 in steps of 0.1
        double t = i * 0.1; // compute current t
        Point2D pt = yoke.evaluate(t); // get (x, y) on curve
        double k = yoke.curvature(t); // get curvature kappa(t)
        cout << "  " << setprecision(1) << t // print t
             << "   " << setw(7) << setprecision(3) << pt.x // print x
             << "    " << setw(7) << setprecision(3) << pt.y // print y
             << "    " << setw(8) << setprecision(4) << k << "\n"; // print curvature
    }

    string outFile = "yoke_vector_draft.svg"; // output svg filename
    if (exportSVG(yoke, outFile, finalLength)) { // success validation
        cout << "\nSaved vector draft to: " << outFile << "\n"; // print success message
    }

    return 0;
}
