// Optional test-only adapter. All numerical algorithms are executed by the
// pinned upstream Clothoids library, not by this program.
#include "Clothoids.hh"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

// Use the same cases and median-of-five methodology as the Rust benchmark.
// A volatile sink prevents removal of the result without putting I/O in
// the timed loop.
static volatile double sink = 0.0;

template <typename F>
double measure(F&& f, int iterations) {
  for (int n = 0; n < 100; ++n) f();
  std::array<double, 5> times;
  for (double& elapsed : times) {
    const auto begin = std::chrono::steady_clock::now();
    for (int n = 0; n < iterations; ++n) f();
    elapsed = std::chrono::duration<double, std::nano>(
        std::chrono::steady_clock::now() - begin).count() / iterations;
  }
  std::sort(times.begin(), times.end());
  return times[2];
}

static void benchmark() {
  struct Case {const char* name; double q, b; int iterations;};
  const Case cases[] = {
    {"near-straight", 1e-5, -2e-5, 100000},
    {"moderate", 6, -3, 100000},
    {"oscillatory, no stationary point", 3, 2000, 1000},
    {"oscillatory, stationary point", 2000, -1500, 1000}
  };
  const auto print = [](const char* name, double ns) {
    std::cout << std::left << std::setw(36) << name
              << std::right << std::setw(12) << std::fixed
              << std::setprecision(1) << ns << " ns/op\n";
  };
  for (const auto& test : cases) {
    G2lib::ClothoidCurve curve("bench");
    curve.build(0, 0, 0, test.b, 2*test.q, 1);
    print(test.name, measure([&] {
      double x, y;
      curve.eval(1, x, y);
      sink = x+y;
    }, test.iterations));
  }
  print("G1 fitting", measure([] {
    G2lib::ClothoidCurve curve("bench");
    curve.build_G1(0, 0, 0, 4, 2, 0.8, 1e-13);
    sink = curve.length();
  }, 30000));
  print("G2 fitting", measure([] {
    G2lib::G2solve3arc solver;
    if (solver.build(0, 0, 0, 0, 4, 2, 0.8, 0) < 0)
      throw std::runtime_error("G2 benchmark failed");
    sink = solver.total_length();
  }, 10000));
  print("G2 fixed outer lengths", measure([] {
    G2lib::G2solve3arc solver;
    if (solver.build_fixed_length(0.8,0.,0.,0.,0.,2.,4.,2.,0.8,0.)<0)
      throw std::runtime_error("G2 fixed-length benchmark failed");
    sink = solver.total_length();
  }, 10000));
  print("G2 two-arc fitting", measure([] {
    G2lib::G2solve2arc solver;
    if (solver.build(0.,0.,-0.4,1.3,3.308741647,1.962437855,1.445,1.1)<0)
      throw std::runtime_error("G2 two-arc benchmark failed");
    sink = solver.S0().length()+solver.S1().length();
  }, 10000));
  print("G2 CLC fitting", measure([] {
    G2lib::G2solveCLC solver;
    if (solver.build(0.,0.,-0.4,1.3,3.308741647,1.962437855,1.445,1.1)<0)
      throw std::runtime_error("G2 CLC benchmark failed");
    sink = solver.S0().length()+solver.SM().length()+solver.S1().length();
  }, 10000));
  struct ProjectionCase {const char* name; double k, dk, length;};
  for (auto test : {ProjectionCase{"Clothoid projection", -0.2, 0.15, 7},
                    ProjectionCase{"Multi-turn projection", 4, 0.25, 20}}) {
    G2lib::ClothoidCurve curve("bench");
    curve.build(0.2, -0.1, 0.3, test.k, test.dk, test.length);
    print(test.name, measure([&] {
      double x,y,s,t,d;
      curve.closest_point_ISO(0.4,0.8,x,y,s,t,d);
      sink = d+s;
    }, 2000));
  }
  print("Clothoid intersection (cold)", measure([] {
    G2lib::ClothoidCurve a("bench_a"), b("bench_b");
    a.build(0,0,0.2,0,0.8,7);
    b.build(0.3,-0.9,1.4,-0.2,0.15,5);
    G2lib::IntersectList hits;
    a.intersect(b,hits);
    sink = hits.size();
  }, 1000));
  for (int n : {32,128}) {
    std::vector<double> x(n+1), y(n+1);
    for(int i=0;i<=n;i++) { x[i]=8.*i/n; y[i]=std::sin(x[i]); }
    std::string name="Clamped spline ("+std::to_string(n)+" arcs)";
    print(name.c_str(), measure([&] {
      G2lib::ClothoidList curve("spline_bench");
      if (!curve.build_G2(n+1,x.data(),y.data(),std::atan(1.),std::atan(std::cos(8.))))
        throw std::runtime_error("Spline benchmark failed");
      sink=curve.length();
    },n==32 ? 500 : 100));
  }
  std::vector<double> x(257), y(257);
  for(int i=0;i<=256;i++) { x[i]=8.*i/256.; y[i]=std::sin(x[i]); }
  G2lib::ClothoidList a("spline_bench"), b("cross_bench");
  if (!a.build_G2(257,x.data(),y.data(),std::atan(1.),std::atan(std::cos(8.))))
    throw std::runtime_error("Spline query benchmark failed");
  double bx[2]={5.87,5.87}, by[2]={-2.,2.};
  if (!b.build_G1(2,bx,by)) throw std::runtime_error("Line benchmark failed");
  print("Spline projection (warm, 256 arcs)",measure([&] {
    double px,py,s,t,d;
    a.closest_point_ISO(5.84,0.3,px,py,s,t,d);
    sink=d+s;
  },2000));
  print("Spline intersection (warm, 256 arcs)",measure([&] {
    G2lib::IntersectList hits;
    a.intersect(b,hits);
    if (hits.size()!=1) throw std::runtime_error("Spline benchmark unexpected intersection count");
    sink=hits.size();
  },2000));

}

int main(int argc, char** argv) {
  if (argc == 2 && std::string(argv[1]) == "--bench") {
    benchmark();
    return 0;
  }
  std::string line;
  while (std::getline(std::cin, line)) {
    std::istringstream in(line);
    std::string id;
    char type = 0;
    if (!(in >> id >> type)) continue;
    std::ostringstream out;
    out << std::setprecision(17) << std::scientific;
    try {
      if (type == 'F') {
        double a, b, c, re[3], im[3];
        if (!(in >> a >> b >> c)) return 2;
        G2lib::GeneralizedFresnelCS(3, a, b, c, re, im);
        for (int i = 0; i < 3; ++i) out << ',' << re[i] << ',' << im[i];
        // Test the scalar overload separately.
        double x, y;
        G2lib::GeneralizedFresnelCS(a, b, c, x, y);
        out << ',' << x << ',' << y;
      } else if (type == 'G') {
        double x0, y0, th0, x1, y1, th1;
        if (!(in >> x0 >> y0 >> th0 >> x1 >> y1 >> th1)) return 2;
        G2lib::ClothoidCurve curve("reference");
        curve.build_G1(x0, y0, th0, x1, y1, th1, 1e-13);
        out << ',' << curve.length() << ',' << curve.kappa_begin()
            << ',' << curve.dkappa() << ',' << curve.x_end() << ','
            << curve.y_end() << ',' << curve.theta_end();
      } else if (type == 'H' || type == 'D' || type == 'R') {
        double x0, y0, th0, k0, x1, y1, th1, k1;
        if (!(in >> x0 >> y0 >> th0 >> k0 >> x1 >> y1 >> th1 >> k1)) return 2;
        G2lib::G2solve3arc solver;
        int result;
        if (type == 'R') {
          double s0,s1;
          if (!(in >> s0 >> s1)) return 2;
          result = solver.build_fixed_length(s0,x0,y0,th0,k0,s1,x1,y1,th1,k1);
        } else if (type == 'D') {
          double max_turn,max_divergence;
          if (!(in >> max_turn >> max_divergence)) return 2;
          result = solver.build(x0,y0,th0,k0,x1,y1,th1,k1,max_turn,max_divergence);
        } else {
          result = solver.build(x0,y0,th0,k0,x1,y1,th1,k1);
        }
        if (result < 0) {
          std::cout << "RESULT," << id << ",error\n";
          continue;
        }
        const auto& a = solver.S0();
        const auto& b = solver.SM();
        const auto& c = solver.S1();
        const auto pos_error = [](const auto& left, const auto& right) {
          return std::hypot(left.x_end()-right.x_begin(), left.y_end()-right.y_begin());
        };
        const auto heading_error = [](const auto& left, const auto& right) {
          return std::abs(std::remainder(left.theta_end()-right.theta_begin(),
                                         2*std::acos(-1.0)));
        };
        const auto curvature_error = [](const auto& left, const auto& right) {
          return std::abs(left.kappa_end()-right.kappa_begin());
        };
        out << ',' << a.length() + b.length() + c.length()
            << ',' << c.x_end() << ',' << c.y_end()
            << ',' << c.theta_end() << ',' << c.kappa_end()
            << ',' << std::max(pos_error(a, b), pos_error(b, c))
            << ',' << std::max(heading_error(a, b), heading_error(b, c))
            << ',' << std::max(curvature_error(a, b), curvature_error(b, c))
            << ',' << a.length() << ',' << b.length() << ',' << c.length()
            << ',' << a.kappa_end() << ',' << c.kappa_begin();
      } else if (type == 'T' || type == 'L') {
        double x0,y0,th0,k0,x1,y1,th1,k1;
        if (!(in >> x0 >> y0 >> th0 >> k0 >> x1 >> y1 >> th1 >> k1)) return 2;
        // Record the actual upstream segment lengths, curvatures and
        // continuity residuals, including those reported by successful
        // but numerically imperfect builds.
        const auto emit = [&](const auto& a, const G2lib::ClothoidCurve* m, const auto& b) {
          const auto pos = [](const auto& p, const auto& q) {
            return std::hypot(p.x_end()-q.x_begin(), p.y_end()-q.y_begin());
          };
          const auto angle = [](const auto& p, const auto& q) {
            return std::abs(std::remainder(p.theta_end()-q.theta_begin(), 2*std::acos(-1.0)));
          };
          const auto curv = [](const auto& p, const auto& q) {
            return std::abs(p.kappa_end()-q.kappa_begin());
          };
          out << ',' << a.length() << ',' << (m ? m->length() : 0.) << ',' << b.length()
              << ',' << a.kappa_end() << ',' << b.kappa_begin()
              << ',' << (m ? std::max(pos(a,*m),pos(*m,b)) : pos(a,b))
              << ',' << (m ? std::max(angle(a,*m),angle(*m,b)) : angle(a,b))
              << ',' << (m ? std::max(curv(a,*m),curv(*m,b)) : curv(a,b));
        };
        if (type == 'T') {
          G2lib::G2solve2arc solver;
          if (solver.build(x0,y0,th0,k0,x1,y1,th1,k1)<0) {
            std::cout << "RESULT," << id << ",error\n";
            continue;
          }
          emit(solver.S0(),nullptr,solver.S1());
        } else {
          G2lib::G2solveCLC solver;
          if (solver.build(x0,y0,th0,k0,x1,y1,th1,k1)<0) {
            std::cout << "RESULT," << id << ",error\n";
            continue;
          }
          emit(solver.S0(),&solver.SM(),solver.S1());
        }
      } else if (type == 'Q') {
        double x0,y0,th,k,dk,l,qx,qy,s,d;
        if (!(in >> x0 >> y0 >> th >> k >> dk >> l >> qx >> qy >> s >> d)) return 2;
        G2lib::ClothoidCurve curve("geometry_reference");
        curve.build(x0,y0,th,k,dk,l);
        double xmin,ymin,xmax,ymax,px,py,ps,pt,dist,ox,oy;
        curve.bbox(xmin,ymin,xmax,ymax);
        curve.closest_point_ISO(qx,qy,px,py,ps,pt,dist);
        curve.eval_ISO(s,d,ox,oy);
        out << ',' << xmin << ',' << ymin << ',' << xmax << ',' << ymax
            << ',' << ps << ',' << px << ',' << py << ',' << dist << ',' << ox << ',' << oy;
      } else if (type == 'O') {
        double x0,y0,th,k,dk,l,d,qx,qy;
        if (!(in >> x0 >> y0 >> th >> k >> dk >> l >> d >> qx >> qy)) return 2;
        G2lib::ClothoidCurve curve("offset_projection_reference");
        curve.build(x0,y0,th,k,dk,l);
        double x,y,s,t,dist,ex,ey;
        curve.closest_point_ISO(qx,qy,d,x,y,s,t,dist);
        curve.eval_ISO(s,d,ex,ey);
        out << ',' << s << ',' << x << ',' << y << ',' << dist
            << ',' << ex << ',' << ey;
      } else if (type == 'X') {
        double x0,y0,th0,k0,dk0,l0,d0,x1,y1,th1,k1,dk1,l1,d1;
        if (!(in >> x0 >> y0 >> th0 >> k0 >> dk0 >> l0 >> d0
                 >> x1 >> y1 >> th1 >> k1 >> dk1 >> l1 >> d1)) return 2;
        G2lib::ClothoidCurve a("offset_intersection_a"), b("offset_intersection_b");
        a.build(x0,y0,th0,k0,dk0,l0);
        b.build(x1,y1,th1,k1,dk1,l1);
        G2lib::IntersectList hits;
        a.intersect_ISO(d0,b,d1,hits);
        std::sort(hits.begin(),hits.end());
        out << ',' << hits.size();
        for (const auto& hit : hits) out << ',' << hit.first << ',' << hit.second;
      } else if (type == 'B') {
        double x0,y0,th0,x1,y1,th1;
        if (!(in >> x0 >> y0 >> th0 >> x1 >> y1 >> th1)) return 2;
        G2lib::Biarc curve("biarc_reference");
        if (!curve.build(x0,y0,th0,x1,y1,th1)) {
          std::cout << "RESULT," << id << ",error\n";
          continue;
        }
        out << ',' << curve.length() << ',' << curve.C0().length() << ',' << curve.C1().length()
            << ',' << curve.C0().kappa_begin() << ',' << curve.C1().kappa_begin();
      } else if (type == 'I') {
        double x0,y0,th0,k0,dk0,l0,x1,y1,th1,k1,dk1,l1;
        if (!(in >> x0 >> y0 >> th0 >> k0 >> dk0 >> l0 >> x1 >> y1 >> th1 >> k1 >> dk1 >> l1)) return 2;
        G2lib::ClothoidCurve a("intersection_reference_a"), b("intersection_reference_b");
        a.build(x0,y0,th0,k0,dk0,l0);
        b.build(x1,y1,th1,k1,dk1,l1);
        G2lib::IntersectList hits;
        a.intersect(b,hits);
        std::sort(hits.begin(),hits.end());
        out << ',' << hits.size();
        for (const auto& hit : hits) out << ',' << hit.first << ',' << hit.second;
      } else if (type == 'E') {
        double x0,y0,theta,k,dk,l,s,d;
        if (!(in >> x0 >> y0 >> theta >> k >> dk >> l >> s >> d)) return 2;
        G2lib::ClothoidCurve curve("differential_reference");
        curve.build(x0,y0,theta,k,dk,l);
        double thmin,thmax,kmin,kmax;
        curve.theta_min_max(thmin,thmax);
        curve.curvature_min_max(kmin,kmax);
        out << ',' << curve.X_D(s) << ',' << curve.Y_D(s)
            << ',' << curve.X_DD(s) << ',' << curve.Y_DD(s)
            << ',' << curve.X_DDD(s) << ',' << curve.Y_DDD(s)
            << ',' << curve.tx_DDD(s) << ',' << curve.ty_DDD(s)
            << ',' << curve.X_ISO_D(s,d) << ',' << curve.Y_ISO_D(s,d)
            << ',' << curve.X_ISO_DD(s,d) << ',' << curve.Y_ISO_DD(s,d)
            << ',' << curve.X_ISO_DDD(s,d) << ',' << curve.Y_ISO_DDD(s,d)
            << ',' << thmin << ',' << thmax << ',' << kmin << ',' << kmax
            << ',' << curve.theta_total_variation() << ',' << curve.curvature_total_variation()
            << ',' << curve.integral_curvature2() << ',' << curve.integral_jerk2()
            << ',' << curve.integral_snap2();
      } else if (type == 'Y') {
        double x0,y0,th0,x1,y1,th1;
        if (!(in >> x0 >> y0 >> th0 >> x1 >> y1 >> th1)) return 2;
        G2lib::ClothoidCurve curve("g1_derivative_reference");
        G2lib::G2derivative g;
        if (!curve.build_G1_DD(x0,y0,th0,x1,y1,th1,g,1e-13)) {
          std::cout << "RESULT," << id << ",error\n";
          continue;
        }
        out << ',' << g.L__L << ',' << g.L__R << ',' << g.L__LL << ',' << g.L__LR << ',' << g.L__RR
            << ',' << g.k__L << ',' << g.k__R << ',' << g.k__LL << ',' << g.k__LR << ',' << g.k__RR
            << ',' << g.dk__L << ',' << g.dk__R << ',' << g.dk__LL << ',' << g.dk__LR << ',' << g.dk__RR
            << ',' << g.A__L << ',' << g.A__R << ',' << g.A__LL << ',' << g.A__LR << ',' << g.A__RR
            << ',' << g.B__L << ',' << g.B__R << ',' << g.B__LL << ',' << g.B__LR << ',' << g.B__RR;
      } else if (type == 'A' || type == 'C' || type == 'K') {
        double x0,y0,x1,y1,x2,y2,theta;
        bool ok=false;
        G2lib::CircleArc circle("circle_constructor_reference");
        if (type == 'A') {
          if (!(in >> x0 >> y0 >> theta >> x1 >> y1)) return 2;
          ok=circle.build_G1(x0,y0,theta,x1,y1);
        } else {
          if (!(in >> x0 >> y0 >> x1 >> y1 >> x2 >> y2)) return 2;
          if (type=='C') ok=circle.build_3P(x0,y0,x1,y1,x2,y2);
          else {
            G2lib::Biarc biarc("three_point_biarc_reference");
            ok=biarc.build_3P(x0,y0,x1,y1,x2,y2);
            if (ok) out << ',' << biarc.length() << ',' << biarc.C0().length()
                << ',' << biarc.C1().length() << ',' << biarc.C0().kappa_begin()
                << ',' << biarc.C1().kappa_begin() << ',' << biarc.theta_begin()
                << ',' << biarc.theta_middle() << ',' << biarc.theta_end();
          }
        }
        if (!ok) {
          std::cout << "RESULT," << id << ",error\n";
          continue;
        }
        if (type!='K') out << ',' << circle.length() << ',' << circle.kappa_begin()
                            << ',' << circle.theta_begin() << ',' << circle.theta_end();
      } else if (type == 'M') {
        // Generate an independent endpoint from known C++ curve parameters,
        // then record whether the pinned forward solver preserves them.
        double x0,y0,theta,k,dk,l;
        if (!(in >> x0 >> y0 >> theta >> k >> dk >> l)) return 2;
        G2lib::ClothoidCurve source("forward_source"), fit("forward_fit");
        source.build(x0,y0,theta,k,dk,l);
        double x1=source.x_end(), y1=source.y_end();
        out << ',' << x1 << ',' << y1;
        bool ok=false;
        try { ok=fit.build_forward(x0,y0,theta,k,x1,y1); }
        catch (...) { ok=false; }
        out << ',' << int(ok);
        if (ok) out << ',' << fit.length() << ',' << fit.kappa_begin()
                    << ',' << fit.dkappa();
      } else if (type == 'J') {
        int mode,n;
        if (!(in >> mode >> n) || n<2) return 2;
        std::vector<double> x(n),y(n),theta(n);
        for (int i=0;i<n;++i) {
          if (!(in >> x[i] >> y[i])) return 2;
          if (mode==1 && !(in >> theta[i])) return 2;
        }
        G2lib::ClothoidList curve("g1_list_reference");
        bool ok=mode==1 ? curve.build_G1(n,x.data(),y.data(),theta.data())
                        : curve.build_G1(n,x.data(),y.data());
        if (!ok) {
          std::cout << "RESULT," << id << ",error\n";
          continue;
        }
        out << ',' << curve.length();
        for (int i=0;i<n-1;++i) {
          const auto& c=curve.get(i);
          out << ',' << c.length() << ',' << c.kappa_begin() << ',' << c.dkappa()
              << ',' << c.theta_begin();
        }
      } else if (type == 'Z') {
        int mode,n;
        if (!(in >> mode >> n) || n<2) return 2;
        std::vector<double> x(n),y(n);
        for (int i=0;i<n;++i) if (!(in >> x[i] >> y[i])) return 2;
        G2lib::ClothoidList curve("list_completion_reference");
        bool ok;
        if (mode==0) {
          double th0,k0,th1,k1;
          if (!(in >> th0 >> k0 >> th1 >> k1)) return 2;
          ok=curve.build_G2(n,x.data(),y.data(),th0,k0,th1,k1);
        } else {
          ok=curve.build_G1(n,x.data(),y.data());
          if (mode==1) {
            double jump=0;
            ok=ok && curve.smooth_quasi_G2(200,1e-12,jump);
          }
        }
        if (!ok) {
          std::cout << "RESULT," << id << ",error\n";
          continue;
        }
        if (mode<=1) {
          out << ',' << curve.length() << ',' << curve.num_segments();
          for (int i=0;i<curve.num_segments();++i) {
            const auto& c=curve.get(i);
            out << ',' << c.length() << ',' << c.kappa_begin() << ',' << c.dkappa()
                << ',' << c.theta_begin();
          }
        } else {
          double qx,qy,a,b,px,py,ps,t,d;
          int index=-1;
          if (!(in >> qx >> qy >> a >> b)) return 2;
          if (mode==2)
            curve.closest_point_in_s_range_ISO(qx,qy,a,b,px,py,ps,t,d,index);
          else
            curve.closest_point_in_range_ISO(qx,qy,int(a),int(b),px,py,ps,t,d,index);
          out << ',' << ps << ',' << px << ',' << py << ',' << d << ',' << t << ',' << index;
        }
      } else if (type == 'U') {
        double x0,y0,th0,x1,y1,th1,k;
        if (!(in >> x0 >> y0 >> th0 >> x1 >> y1 >> th1 >> k)) return 2;
        G2lib::Dubins curve("dubins_reference");
        if (!curve.build(x0,y0,th0,x1,y1,th1,k)) {
          std::cout << "RESULT," << id << ",error\n";
          continue;
        }
        out << ',' << curve.icode() << ',' << curve.length() << ','
            << curve.C0().length() << ',' << curve.C1().length() << ',' << curve.C2().length()
            << ',' << curve.length_Dalpha() << ',' << curve.length_Dbeta();
      } else if (type == 'V') {
        int method;
        double x0,y0,th0,xm,ym,x1,y1,th1,k;
        if (!(in >> method >> x0 >> y0 >> th0 >> xm >> ym >> x1 >> y1 >> th1 >> k)) return 2;
        G2lib::Dubins3p curve("dubins3p_reference");
        curve.set_tolerance(1e-8);
        curve.set_max_evaluation(10000);
        const auto mode=method==0 ? G2lib::Dubins3pBuildType::SAMPLE_ONE_DEGREE
                      : method==2 ? G2lib::Dubins3pBuildType::ELLIPSE
                                  : G2lib::Dubins3pBuildType::PATTERN_TRICHOTOMY;
        if (!curve.build(x0,y0,th0,xm,ym,x1,y1,th1,k,mode)) {
          std::cout << "RESULT," << id << ",error\n";
          continue;
        }
        out << ',' << curve.icode0() << ',' << curve.icode1() << ',' << curve.length()
            << ',' << curve.theta3_begin()
            << ',' << curve.length0()+curve.length1()+curve.length2();
      } else if (type == 'a') {
        int mode;
        double x0,y0,x1,y1,th,k;
        if (!(in >> mode >> x0 >> y0 >> x1 >> y1 >> th >> k)) return 2;
        G2lib::Dubins curve("range_reference");
        double angles[32];
        int count= mode==0 ? curve.get_range_angles_end(x0,y0,th,x1,y1,k,angles)
                           : curve.get_range_angles_begin(x0,y0,x1,y1,th,k,angles);
        out << ',' << count;
        for (int i=0;i<count;++i) out << ',' << angles[i];
      } else if (type == 'p') {
        int n;
        double x,y,th;
        if (!(in >> n >> x >> y >> th) || n<2) return 2;
        std::vector<double> s(n), k(n);
        for (int i=0;i<n;++i) if (!(in >> s[i] >> k[i])) return 2;
        G2lib::ClothoidList curve("profile_reference");
        if (!curve.build(x,y,th,n,s.data(),k.data())) {
          std::cout << "RESULT," << id << ",error\n";
          continue;
        }
        std::vector<double> ns(n), nt(n), nk(n), nx(n), ny(n);
        curve.get_STK(ns.data(),nt.data(),nk.data());
        curve.get_XY(nx.data(),ny.data());
        out << ',' << curve.length();
        for (int i=0;i<n;++i)
          out << ',' << ns[i] << ',' << nx[i] << ',' << ny[i] << ',' << nt[i] << ',' << nk[i];
      } else if (type == 'W') {
        int n;
        double qx,qy,s;
        if (!(in >> n >> qx >> qy >> s) || n<2) return 2;
        std::vector<double> x(n), y(n);
        for (int i=0;i<n;++i) if (!(in >> x[i] >> y[i])) return 2;
        G2lib::PolyLine curve("polyline_reference");
        curve.build(n,x.data(),y.data());
        double xmin,ymin,xmax,ymax,px,py,ps,pt,dist,ex,ey;
        curve.bbox(xmin,ymin,xmax,ymax);
        curve.closest_point_ISO(qx,qy,px,py,ps,pt,dist);
        curve.eval(s,ex,ey);
        out << ',' << curve.length() << ',' << xmin << ',' << ymin << ',' << xmax << ',' << ymax
            << ',' << ps << ',' << px << ',' << py << ',' << dist << ',' << ex << ',' << ey;
      } else if (type == 'N') {
        int target,n;
        if (!(in >> target >> n) || target < 4 || target > 9 || n < 2) return 2;
        std::vector<double> x(n),y(n),theta(n);
        for (int i=0;i<n;++i) if (!(in >> x[i] >> y[i])) return 2;
        G2lib::ClothoidSplineG2 solver;
        const auto tt=static_cast<G2lib::TargetType>(target-1);
        if (!solver.build_PN(n,x.data(),y.data(),theta.data(),tt)) {
          std::cout << "RESULT," << id << ",error\n";
          continue;
        }
        double length=0,objective=0;
        solver.objective(theta.data(),objective);
        for (int i=0;i+1<n;++i) {
          G2lib::ClothoidCurve c("variational_reference");
          c.build_G1(x[i],y[i],theta[i],x[i+1],y[i+1],theta[i+1],1e-13);
          length+=c.length();
        }
        out << ',' << objective << ',' << length;
        for (double heading:theta) out << ',' << heading;
      } else if (type == 'S' || type == 'P') {
        // P1 and P2 are the clamped and cyclic interpolation problems
        // in Bertolazzi & Frego's clothoid-spline paper.
        int n;
        if (!(in >> n) || n < 2) return 2;
        double start = 0, end = 0;
        if (type == 'S' && !(in >> start >> end)) return 2;
        std::vector<double> x(n), y(n), theta(n);
        for (int i = 0; i < n; ++i)
          if (!(in >> x[i] >> y[i])) return 2;
        G2lib::ClothoidSplineG2 solver;
        bool ok = type == 'S'
            ? solver.build_P1(n, x.data(), y.data(), theta.data(), start, end)
            : solver.build_P2(n, x.data(), y.data(), theta.data());
        if (!ok) {
          std::cout << "RESULT," << id << ",error\n";
          continue;
        }
        double length = 0;
        for (int i = 0; i + 1 < n; ++i) {
          G2lib::ClothoidCurve curve("spline_reference");
          curve.build_G1(x[i], y[i], theta[i], x[i+1], y[i+1], theta[i+1], 1e-13);
          length += curve.length();
        }
        out << ',' << length;
        for (double heading : theta) out << ',' << heading;
      } else {
        return 2;
      }
      std::cout << "RESULT," << id << ",ok" << out.str() << '\n';
    } catch (const std::exception& e) {
      std::cerr << id << ": " << e.what() << '\n';
      std::cout << "RESULT," << id << ",error\n";
    } catch (...) {
      std::cout << "RESULT," << id << ",error\n";
    }
  }
}
