/*********************************************
Kod stanowi uzupe�nienie materia��w do �wicze�
w ramach przedmiotu metody optymalizacji.
Kod udost�pniony na licencji CC BY-SA 3.0
Autor: dr in�. �ukasz Sztangret
Katedra Informatyki Stosowanej i Modelowania
Akademia G�rniczo-Hutnicza
Data ostatniej modyfikacji: 15.09.2026
*********************************************/

#include"opt_alg.h"
#include <iomanip>
#include <algorithm>
using namespace std;

void lab0();
void lab1();
void lab2();
void lab3();
void lab4();
void lab4Generate();
void lab5();
void lab6();
void lab6Generate();
string to_csv_str(double val)
{
	if (isnan(val))
		return "Brak zbieznosci";
	ostringstream oss;
	oss << setprecision(20) << val; 
	string s = oss.str();
	replace(s.begin(), s.end(), '.', ',');
	return s;
}

int main()
{
	try
	{
        lab6Generate();
		lab6();

	}
	catch (string EX_INFO)
	{
		cerr << "ERROR:\n";
		cerr << EX_INFO << endl << endl;
	}
	return 0;
}

void lab0()
{
	double epsilon;												// dok�adno��
	int Nmax;													// maksymalna liczba wywo�a� funkcji celu
	matrix lb, ub;												// dolne oraz g�rne ograniczenie
	solution opt;												// rozwi�zanie optymalne znalezione przez algorytm
	if (0) // Funkcja testowa
	{
		epsilon = 1e-2;
		Nmax = 10000;
		lb = matrix(2, 1, -5);
		ub = matrix(2, 1, 5);
		matrix a(2, 1);											// dok�adne rozwi�zanie optymalne
		a(0) = -1;
		a(1) = 2;
		opt = MC(ff0T, 2, lb, ub, epsilon, Nmax, a);			// wywo�anie procedury optymalizacji
		cout << opt << endl << endl;							// wypisanie wyniku
		solution::clear_calls();								// wyzerowanie licznik�w
		int* n = get_size(opt.ud);
		cout << n[0] << '\t' << n[1] << endl << endl;
	}
	if (1) // Wahad�o
	{
		Nmax = 1000;
		epsilon = 1e-2;
		lb = 0, ub = 5;
		double teta_opt = 1;									// maksymalne wychylenie wahad�a
		opt = MC(ff0R, 1, lb, ub, epsilon, Nmax, teta_opt);		// wywo�anie procedury optymalizacji
		cout << opt << endl << endl;							// wypisanie wyniku
		solution::clear_calls();								// wyzerowanie licznik�w

		// Zapis zmian warto�ci funckji celu do pliku
		ofstream Sout("optymalicja_lab0.csv");					// definiujemy strumie� do pliku .csv
		Sout << opt.ud;											// zapisujemy wyniki w pliku
		Sout.close();											// zamykamy strumie�

		// Zapis symulacji do pliku csv
		matrix Y0 = matrix(2, 1),								// Y0 zawiera warunki pocz�tkowe
			MT = matrix(2, new double[2] { m2d(opt.x), 0.5 });	// MT zawiera moment si�y dzia�aj�cy na wahad�o oraz czas dzia�ania
		matrix* Y = solve_ode(df0, 0, 0.1, 20, Y0, NAN, MT);	// rozwi�zujemy r�wnanie r�niczkowe
		Sout.open("symulacja_lab0.csv");						// otwieramy plik .csv
		Sout << hcat(Y[0], Y[1]);								// zapisyjemy wyniki w pliku
		Sout.close();											// zamykamy strumie�
		Y[0].~matrix();											// usuwamy z pami�ci rozwi�zanie RR
		Y[1].~matrix();
	}
}

void lab1()
{

	const double eps_fib = 1e-4;
	const double eps_lag = 1e-4;
	const double gamma_lag = 1e-6;
	const double krok_d = 5.0;
	const int limit_nmax = 10000;
	
	double wsp_alfy[3] = { 1.25, 2.1, 2.7 };
	solution optymalne;
	
	ofstream plik_tabela1("tabela1.csv");
	plik_tabela1 << "Współczynnik ekspansji;Lp.;x(0);a;b;Liczba wywołań funkcji celu;x*;y*;Liczba wywołań funkcji celu;Minimum lokalne/globalne;x*;y*;Liczba wywołań funkcji celu;Minimum lokalne/globalne" << endl;
	
	ofstream plik_tabela2("tabela2.csv");
	plik_tabela2 << "Współczynnik ekspansji;Średnia f_calls eksp.;Średnia f_calls fib;Minima globalne fib;Minima lokalne fib;Średnia f_calls lag;Minima globalne lag;Minima lokalne lag;Brak zbieżności lag" << endl;
	
	for (int idx_a = 0; idx_a < 3; ++idx_a)
	{
		int numer_porzadkowy = 1;
		
		double suma_f_eksp = 0.0;
		double suma_f_fib = 0.0;
		int fib_globalne = 0;
		int fib_lokalne = 0;
		
		double suma_f_lag = 0.0;
		int lag_globalne = 0;
		int lag_lokalne = 0;
		int lag_brak_zbieznosci = 0;
		int lag_udane_proby = 0;
		
		for (int proba = 0; proba < 100; ++proba)
		{
			double x0_start = 200.0 * m2d(rand_mat()) - 100.0;
			double* przedzial_eksp = expansion(ff1T, x0_start, krok_d, wsp_alfy[idx_a], limit_nmax);
			double wywolania_eksp = solution::f_calls;
			suma_f_eksp += wywolania_eksp;
			solution::clear_calls();
			
			optymalne = fib(ff1T, przedzial_eksp[0], przedzial_eksp[1], eps_fib);
			double fib_x_val = m2d(optymalne.x);
			double fib_y_val = m2d(optymalne.y);
			double wywolania_fib = solution::f_calls;
			suma_f_fib += wywolania_fib;
			
			string fib_typ_min = (fib_y_val < -0.5) ? "Minimum globalne" : "Minimum lokalne";
			if (fib_y_val < -0.5)
				fib_globalne++;
			else
				fib_lokalne++;
			solution::clear_calls();
			
			string lag_x_str = "Brak zbieznosci";
			string lag_y_str = "Brak zbieznosci";
			double wywolania_lag = 0;
			string lag_typ_min = "Brak zbieżności";
			
			try
			{
				optymalne = lag(ff1T, przedzial_eksp[0], przedzial_eksp[1], eps_lag, gamma_lag, limit_nmax);
				double lx = m2d(optymalne.x);
				double ly = m2d(optymalne.y);
				wywolania_lag = solution::f_calls;
				
				if (!isnan(lx) && !isnan(ly))
				{
					lag_x_str = to_csv_str(lx);
					lag_y_str = to_csv_str(ly);
					lag_udane_proby++;
					suma_f_lag += wywolania_lag;
					
					if (ly < -0.5)
					{
						lag_typ_min = "Minimum globalne";
						lag_globalne++;
					}
					else
					{
						lag_typ_min = "Minimum lokalne";
						lag_lokalne++;
					}
				}
				else
				{
					lag_brak_zbieznosci++;
				}
			}
			catch (string&) 
			{
				wywolania_lag = solution::f_calls;
				lag_brak_zbieznosci++;
			}
			catch (const char*&) 
			{
				wywolania_lag = solution::f_calls;
				lag_brak_zbieznosci++;
			}
			catch (...) 
			{
				wywolania_lag = solution::f_calls;
				lag_brak_zbieznosci++;
			}
			solution::clear_calls();

			plik_tabela1 << to_csv_str(wsp_alfy[idx_a]) << ";" 
			             << numer_porzadkowy++ << ";" 
			             << to_csv_str(x0_start) << ";" 
			             << to_csv_str(przedzial_eksp[0]) << ";" 
			             << to_csv_str(przedzial_eksp[1]) << ";" 
			             << wywolania_eksp << ";" 
			             << to_csv_str(fib_x_val) << ";" 
			             << to_csv_str(fib_y_val) << ";" 
			             << wywolania_fib << ";" 
			             << fib_typ_min << ";" 
			             << lag_x_str << ";" 
			             << lag_y_str << ";" 
			             << wywolania_lag << ";" 
			             << lag_typ_min << endl;
			
			delete[] przedzial_eksp;
		}
		
		double sr_lag_calls = (lag_udane_proby > 0) ? (suma_f_lag / lag_udane_proby) : 0.0;
		plik_tabela2 << to_csv_str(wsp_alfy[idx_a]) << ";"
		             << to_csv_str(suma_f_eksp / 100.0) << ";"
		             << to_csv_str(suma_f_fib / 100.0) << ";"
		             << fib_globalne << ";"
		             << fib_lokalne << ";"
		             << to_csv_str(sr_lag_calls) << ";"
		             << lag_globalne << ";"
		             << lag_lokalne << ";"
		             << lag_brak_zbieznosci << endl;
	}
	plik_tabela1.close();
	plik_tabela2.close();

	double real_x0 = 0.005;
	double* real_przedzial = expansion(ff1R, real_x0, 0.001, 2.0, limit_nmax);
	double real_ce = solution::f_calls;
	solution::clear_calls();

	optymalne = fib(ff1R, real_przedzial[0], real_przedzial[1], 1e-5);
	matrix DA_fib_mat = optymalne.x;
	double real_fy = m2d(optymalne.y);
	double real_cf = solution::f_calls;
	solution::clear_calls();

	matrix DA_lag_mat = DA_fib_mat;
	double real_ly = real_fy;
	double real_cl = 0;
	try
	{
		optymalne = lag(ff1R, real_przedzial[0], real_przedzial[1], 1e-5, 1e-6, limit_nmax);
		DA_lag_mat = optymalne.x;
		real_ly = m2d(optymalne.y);
		real_cl = solution::f_calls;
	}
	catch (...)
	{
		real_cl = solution::f_calls;
	}
	solution::clear_calls();

	ofstream plik_tabela3("tabela3.csv");
	plik_tabela3 << "metoda (1 = Fibonacci, 2 = Lagrange);x0 [cm2];a [cm2];b [cm2];f_calls eksp.;D_A [cm2];y;f_calls" << endl;
	plik_tabela3 << "1;" << to_csv_str(real_x0 * 1e4) << ";" << to_csv_str(real_przedzial[0] * 1e4) << ";" << to_csv_str(real_przedzial[1] * 1e4) << ";" << real_ce << ";" << to_csv_str(m2d(DA_fib_mat) * 1e4) << ";" << to_csv_str(real_fy) << ";" << real_cf << endl;
	plik_tabela3 << "2;" << to_csv_str(real_x0 * 1e4) << ";" << to_csv_str(real_przedzial[0] * 1e4) << ";" << to_csv_str(real_przedzial[1] * 1e4) << ";" << real_ce << ";" << to_csv_str(m2d(DA_lag_mat) * 1e4) << ";" << to_csv_str(real_ly) << ";" << real_cl << endl;
	plik_tabela3.close();
	delete[] real_przedzial;

	matrix stan_poczatkowy(3, new double[3] { 5.0, 1.0, 20.0 });
	matrix* wynik_ode_fib = solve_ode(df1, 0.0, 1.0, 2000, stan_poczatkowy, NAN, matrix(m2d(DA_fib_mat)));
	matrix* wynik_ode_lag = solve_ode(df1, 0.0, 1.0, 2000, stan_poczatkowy, NAN, matrix(m2d(DA_lag_mat)));
	
	ofstream plik_symulacja("symulacja.csv");
	plik_symulacja << "t;V_A fib;V_A lag;V_B fib;V_B lag;T_B fib;T_B lag" << endl;
	
	int kroki = get_len(wynik_ode_fib[0]);
	for (int k = 0; k < kroki; ++k)
	{
		plik_symulacja << to_csv_str(wynik_ode_fib[0](k)) << ";"
		               << to_csv_str(wynik_ode_fib[1](k, 0)) << ";"
		               << to_csv_str(wynik_ode_lag[1](k, 0)) << ";"
		               << to_csv_str(wynik_ode_fib[1](k, 1)) << ";"
		               << to_csv_str(wynik_ode_lag[1](k, 1)) << ";"
		               << to_csv_str(wynik_ode_fib[1](k, 2)) << ";"
		               << to_csv_str(wynik_ode_lag[1](k, 2)) << endl;
	}
	plik_symulacja.close();
	
	delete[] wynik_ode_fib;
	delete[] wynik_ode_lag;

	ofstream plik_wykres("wykres.csv");
	plik_wykres << "x;y" << endl;
	for (double x_val = -100.0; x_val <= 100.0; x_val += 0.5)
	{
		solution punkt;
		punkt.x = x_val;
		punkt.fit_fun(ff1T);
		plik_wykres << to_csv_str(x_val) << ";" << to_csv_str(m2d(punkt.y)) << endl;
	}
	plik_wykres.close();
}

void lab2()
{
    const double eps = 1e-3;
    const int Nmax = 1000;
    const double alphaHJ = 0.5;
    const double alphaR = 2.0;
    const double beta = 0.5;

    // =========================================================
    // 5.a Testowa funkcja celu
    // =========================================================
    double steps[3] = { 0.05, 0.1, 0.2 };

    // Tabela 1: nagłówki 1:1 z szablonu Excela
    ofstream plik_tab1("tabela1.csv");
    plik_tab1 << "Długość kroku;Lp.;x1(0);x2(0);"
              << "x1*;x2*;y*;Liczba wywołań funkcji celu;Minimum globalne [TAK/NIE];"
              << "x1*;x2*;y*;Liczba wywołań funkcji celu;Minimum globalne [TAK/NIE]\n";

    // Tabela 2: wartości średnie dla minimów globalnych
    ofstream plik_tab2("tabela2.csv");
    plik_tab2 << "Długość kroku;"
              << "x1*;x2*;y*;Liczba wywołań funkcji celu;Liczba minimów globalnych;"
              << "x1*;x2*;y*;Liczba wywołań funkcji celu;Liczba minimów globalnych\n";

    for (int is = 0; is < 3; ++is)
    {
        double s = steps[is];
        double s_tab[2] = { s, s };
        matrix s0(2, s_tab);

        // Sumy do wyliczenia średnich z prób zakończonych minimum globalnym
        double sum_x1_hj = 0, sum_x2_hj = 0, sum_y_hj = 0, sum_calls_hj = 0;
        int glob_hj = 0;

        double sum_x1_r = 0, sum_x2_r = 0, sum_y_r = 0, sum_calls_r = 0;
        int glob_r = 0;

        for (int i = 0; i < 100; ++i)
        {
            matrix r = rand_mat(2, 1);
            double x0_arr[2] = { 2.0 * r(0, 0) - 1.0, 2.0 * r(1, 0) - 1.0 };
            matrix x0(2, x0_arr);

            // Hooke-Jeeves
            solution::clear_calls();
            solution opt_hj = HJ(ff2T, x0, s, alphaHJ, eps, Nmax);
            double calls_hj = solution::f_calls;
            double y_hj = m2d(opt_hj.y);
            bool is_glob_hj = (y_hj < 0.05);

            if (is_glob_hj)
            {
                glob_hj++;
                sum_x1_hj += opt_hj.x(0, 0);
                sum_x2_hj += opt_hj.x(1, 0);
                sum_y_hj += y_hj;
                sum_calls_hj += calls_hj;
            }

            // Rosenbrock
            solution::clear_calls();
            solution opt_r = Rosen(ff2T, x0, s0, alphaR, beta, eps, Nmax);
            double calls_r = solution::f_calls;
            double y_r = m2d(opt_r.y);
            bool is_glob_r = (y_r < 0.05);

            if (is_glob_r)
            {
                glob_r++;
                sum_x1_r += opt_r.x(0, 0);
                sum_x2_r += opt_r.x(1, 0);
                sum_y_r += y_r;
                sum_calls_r += calls_r;
            }
            solution::clear_calls();

            plik_tab1 << to_csv_str(s) << ";"
                      << (i + 1) << ";"
                      << to_csv_str(x0(0, 0)) << ";"
                      << to_csv_str(x0(1, 0)) << ";"
                      << to_csv_str(opt_hj.x(0, 0)) << ";"
                      << to_csv_str(opt_hj.x(1, 0)) << ";"
                      << to_csv_str(y_hj) << ";"
                      << calls_hj << ";"
                      << (is_glob_hj ? "TAK" : "NIE") << ";"
                      << to_csv_str(opt_r.x(0, 0)) << ";"
                      << to_csv_str(opt_r.x(1, 0)) << ";"
                      << to_csv_str(y_r) << ";"
                      << calls_r << ";"
                      << (is_glob_r ? "TAK" : "NIE") << "\n";
        }

        // Zapis wiersza podsumowania do Tabeli 2
        plik_tab2 << to_csv_str(s) << ";"
                  << (glob_hj > 0 ? to_csv_str(sum_x1_hj / glob_hj) : "-") << ";"
                  << (glob_hj > 0 ? to_csv_str(sum_x2_hj / glob_hj) : "-") << ";"
                  << (glob_hj > 0 ? to_csv_str(sum_y_hj / glob_hj) : "-") << ";"
                  << (glob_hj > 0 ? to_csv_str(sum_calls_hj / glob_hj) : "-") << ";"
                  << glob_hj << ";"
                  << (glob_r > 0 ? to_csv_str(sum_x1_r / glob_r) : "-") << ";"
                  << (glob_r > 0 ? to_csv_str(sum_x2_r / glob_r) : "-") << ";"
                  << (glob_r > 0 ? to_csv_str(sum_y_r / glob_r) : "-") << ";"
                  << (glob_r > 0 ? to_csv_str(sum_calls_r / glob_r) : "-") << ";"
                  << glob_r << "\n";
    }

    plik_tab1.close();
    plik_tab2.close();

    // =========================================================
    // Arkusz: Wykres 
    // =========================================================
    {
        // Losujemy punkt startowy w przedziale [-1, 1] z pełną precyzją
        matrix r_plot = rand_mat(2, 1);
        double x0_plot[2] = { 2.0 * r_plot(0, 0) - 1.0, 2.0 * r_plot(1, 0) - 1.0 };
        matrix x0_p(2, x0_plot);

        double s_plot = 0.5; // Krok 0.5 jak w konspekcie i na wzorcu
        double s0_p_arr[2] = { s_plot, s_plot };
        matrix s0_p(2, s0_p_arr);

        // 1. Hooke-Jeeves: rejestracja punktu bazowego XB w KAŻDEJ iteracji
        vector<pair<double, double>> path_hj;
        solution XB(x0_p), XB_old, X;
        XB.fit_fun(ff2T);
        path_hj.push_back({ XB.x(0, 0), XB.x(1, 0) }); // iteracja 0

        double s_curr = s_plot;
        solution::clear_calls();

        while (true)
        {
            X = HJ_trial(ff2T, XB, s_curr);
            if (X.y < XB.y)
            {
                while (true)
                {
                    XB_old = XB;
                    XB = X;
                    path_hj.push_back({ XB.x(0, 0), XB.x(1, 0) });

                    double next_x[2] = { 2.0 * XB.x(0, 0) - XB_old.x(0, 0),
                                         2.0 * XB.x(1, 0) - XB_old.x(1, 0) };
                    X.x = matrix(2, next_x);
                    X.fit_fun(ff2T);
                    X = HJ_trial(ff2T, X, s_curr);

                    if (X.y >= XB.y || solution::f_calls > Nmax)
                        break;
                }
            }
            else
            {
                s_curr *= alphaHJ;
                // Zapisujemy punkt bazowy również przy zmniejszaniu kroku (jak na wzorcu)
                path_hj.push_back({ XB.x(0, 0), XB.x(1, 0) });
            }

            if (s_curr < eps || solution::f_calls > Nmax)
                break;
        }

        // 2. Rosenbrock: rejestracja punktu bazowego XB po każdym obiegu kierunków
        vector<pair<double, double>> path_r;
        XB = solution(x0_p);
        XB.fit_fun(ff2T);
        path_r.push_back({ XB.x(0, 0), XB.x(1, 0) }); // iteracja 0

        int n_dim = 2;
        matrix l(n_dim, 1), p(n_dim, 1), s_vec(s0_p), D = ident_mat(n_dim);
        solution::clear_calls();

        while (true)
        {
            for (int j = 0; j < n_dim; ++j)
            {
                X.x = XB.x + s_vec(j, 0) * D[j];
                X.fit_fun(ff2T);
                if (X.y < XB.y)
                {
                    XB = X;
                    l(j, 0) += s_vec(j, 0);
                    s_vec(j, 0) *= alphaR;
                }
                else
                {
                    p(j, 0) += 1.0;
                    s_vec(j, 0) *= -beta;
                }
            }
            path_r.push_back({ XB.x(0, 0), XB.x(1, 0) });

            bool change = true;
            for (int j = 0; j < n_dim; ++j)
                if (l(j, 0) == 0.0 || p(j, 0) == 0.0)
                {
                    change = false;
                    break;
                }

            if (change)
            {
                matrix Q(n_dim, n_dim), v(n_dim, 1);
                for (int i = 0; i < n_dim; ++i)
                    for (int j = 0; j <= i; ++j)
                        Q(i, j) = l(i, 0);
                Q = D * Q;
                v = Q[0] / norm(Q[0]);
                D.set_col(v, 0);

                for (int i = 1; i < n_dim; ++i)
                {
                    matrix temp(n_dim, 1);
                    for (int j = 0; j < i; ++j)
                        temp = temp + trans(Q[i]) * D[j] * D[j];
                    v = (Q[i] - temp) / norm(Q[i] - temp);
                    D.set_col(v, i);
                }
                s_vec = s0_p;
                l = matrix(n_dim, 1);
                p = matrix(n_dim, 1);
            }

            double max_s = abs(s_vec(0, 0));
            if (max_s < abs(s_vec(1, 0)))
                max_s = abs(s_vec(1, 0));

            if (max_s < eps || solution::f_calls > Nmax)
                break;
        }

        // Zapis do pliku arkusz_wykres.csv z 6 miejscami po przecinku
        ofstream plik_w("arkusz_wykres.csv");
        plik_w << fixed << setprecision(6);
        plik_w << "Nr iteracji;x1*(HJ);x2*(HJ);x1*(Rosen);x2*(Rosen)\n";
        size_t max_iter = max(path_hj.size(), path_r.size());
        for (size_t it = 0; it < max_iter; ++it)
        {
            plik_w << it << ";";
            if (it < path_hj.size())
            {
                string s1 = to_string(path_hj[it].first);
                string s2 = to_string(path_hj[it].second);
                // wymuszenie polskiego przecinka
                replace(s1.begin(), s1.end(), '.', ',');
                replace(s2.begin(), s2.end(), '.', ',');
                // format do 6 cyfr po przecinku
                plik_w << s1.substr(0, s1.find(',') + 7) << ";" << s2.substr(0, s2.find(',') + 7) << ";";
            }
            else
                plik_w << ";;";

            if (it < path_r.size())
            {
                string s1 = to_string(path_r[it].first);
                string s2 = to_string(path_r[it].second);
                replace(s1.begin(), s1.end(), '.', ',');
                replace(s2.begin(), s2.end(), '.', ',');
                plik_w << s1.substr(0, s1.find(',') + 7) << ";" << s2.substr(0, s2.find(',') + 7) << "\n";
            }
            else
                plik_w << ";\n";
        }
        plik_w.close();
        solution::clear_calls();
    }

    // =========================================================
    // 5.b Problem rzeczywisty (Tabela 3 i Symulacja)
    // =========================================================
    double s_real = 2.0;
    double s0_real_arr[2] = { s_real, s_real };
    matrix s0_real(2, s0_real_arr);

    matrix r_real = rand_mat(2, 1);
    double x0_real_arr[2] = { 20.0 * r_real(0, 0), 20.0 * r_real(1, 0) };
    matrix x0_real(2, x0_real_arr);

    // HJ
    solution::clear_calls();
    solution real_hj = HJ(ff2R, x0_real, s_real, alphaHJ, eps, Nmax);
    double calls_real_hj = solution::f_calls;
    solution::clear_calls();

    // Rosenbrock
    solution real_r = Rosen(ff2R, x0_real, s0_real, alphaR, beta, eps, Nmax);
    double calls_real_r = solution::f_calls;
    solution::clear_calls();

    // Tabela 3
    ofstream plik_tab3("tabela3.csv");
    plik_tab3 << "Długość kroku;k1*;k2*;Q*;Liczba wywołań funkcji celu;k1*;k2*;Q*;Liczba wywołań funkcji celu\n";
    plik_tab3 << to_csv_str(s_real) << ";"
              << to_csv_str(real_hj.x(0, 0)) << ";"
              << to_csv_str(real_hj.x(1, 0)) << ";"
              << to_csv_str(m2d(real_hj.y)) << ";"
              << calls_real_hj << ";"
              << to_csv_str(real_r.x(0, 0)) << ";"
              << to_csv_str(real_r.x(1, 0)) << ";"
              << to_csv_str(m2d(real_r.y)) << ";"
              << calls_real_r << "\n";
    plik_tab3.close();

    // Arkusz Symulacja: symulacja dla obu metod
    double y0_tab[2] = { 0.0, 0.0 };
    matrix Y0(2, y0_tab);
    double yref_tab[2] = { 3.14, 0.0 };
    matrix Y_ref(2, yref_tab);

    matrix* Y_sim_hj = solve_ode(df2, 0.0, 0.1, 100.0, Y0, Y_ref, real_hj.x);
    matrix* Y_sim_r  = solve_ode(df2, 0.0, 0.1, 100.0, Y0, Y_ref, real_r.x);

    ofstream plik_sym("symulacja.csv");
    plik_sym << "t;alpha_HJ;omega_HJ;alpha_Rosen;omega_Rosen\n";
    int* sim_sz = get_size(Y_sim_hj[0]);
    int n_steps = sim_sz[0];
    for (int t = 0; t < n_steps; ++t)
    {
        plik_sym << to_csv_str(Y_sim_hj[0](t, 0)) << ";"
                 << to_csv_str(Y_sim_hj[1](t, 0)) << ";"
                 << to_csv_str(Y_sim_hj[1](t, 1)) << ";"
                 << to_csv_str(Y_sim_r[1](t, 0)) << ";"
                 << to_csv_str(Y_sim_r[1](t, 1)) << "\n";
    }
    plik_sym.close();
    delete[] sim_sz;
    delete[] Y_sim_hj;
    delete[] Y_sim_r;

    cout << "Wygenerowano pliki\n";
}

void lab3()
{

    matrix x0; // Punkt początkowy optymalizacji

    // c_ex - początkowy współczynnik zewnętrznej funkcji kary
    // c_in - początkowy współczynnik wewnętrznej funkcji kary
    // dc_ex - współczynnik zwiększania kary zewnętrznej
    // dc_in - współczynnik zmniejszania kary wewnętrznej
    // epsilon - dokładność optymalizacji

    double c_ex, c_in, dc_ex, dc_in, epsilon;

    int Nmax;     // Maksymalna liczba wywołań funkcji celu
    solution opt; // Obiekt przechowujący rozwiązanie

    // ==========================================
    // CZĘŚĆ 1 - FUNKCJA TESTOWA
    // ==========================================

    if (1) // Funkcja testowa
    {
        // Parametr ograniczenia:
        //
        // x1^2 + x2^2 <= a^2
        //
        // W konspekcie należy przyjąć kolejno:
        // a = 4, a = 4.4934 oraz a = 5.
        //
        // Tutaj rozpatrujemy przypadek a = 4.

        //matrix a(4);

        double param_a[3] = { 4.0, 4.4934, 5.0 };

        // Początkowa wartość współczynnika kary zewnętrznej.
        c_ex = 1;

        // Początkowa wartość współczynnika kary wewnętrznej.
        c_in = 10;

        // W metodzie zewnętrznej zwiększamy karę
        // po każdej optymalizacji.
        //
        // Przykład: 1 -> 2 -> 4 -> 8 -> ...

        dc_ex = 2;

        // W metodzie wewnętrznej zmniejszamy
        // współczynnik funkcji bariery.
        //
        // Przykład: 10 -> 5 -> 2.5 -> 1.25 -> ...

        dc_in = 0.5;

        epsilon = 1e-4;
        Nmax = 10000;

        // Losujemy punkt początkowy.
        //
        // rand_mat(2,1) zwraca dwie liczby losowe
        // z przedziału [0,1].
        //
        // Po przekształceniu otrzymujemy współrzędne
        // z przedziału [1,6].

        ofstream plik_t1("tabela1.csv");
        plik_t1 << "Parametr a;Lp.;x1(0);x2(0);x1*;x2*;r*;y*;Liczba wywołań funkcji celu;x1*;x2*;r*;y*;Liczba wywołań funkcji celu\n";

        ofstream plik_t2("tabela2.csv");
        plik_t2 << "Parametr a;x1*;x2*;r*;y*;Liczba wywołań funkcji celu;x1*;x2*;r*;y*;Liczba wywołań funkcji celu\n";

    

        for (int idx_a = 0; idx_a < 3; ++idx_a)
        {
            double a_val = param_a[idx_a];
            matrix a_mat(a_val);

            double sum_ext_x1 = 0, sum_ext_x2 = 0, sum_ext_r = 0, sum_ext_y = 0, sum_ext_calls = 0;
            double sum_int_x1 = 0, sum_int_x2 = 0, sum_int_r = 0, sum_int_y = 0, sum_int_calls = 0;

            for (int i = 0; i < 100; ++i)
            {
                // Losowanie punktu początkowego wewnątrz koła o promieniu a
                do
                {
                    x0 = 5 * rand_mat(2, 1) + 1;
                
                } while (norm(x0) > a_val || m2d(x0(0)) < 1.0 || m2d(x0(1)) < 1.0);

                double x0_1 = m2d(x0(0));
                double x0_2 = m2d(x0(1));

                // 1. Zewnętrzna funkcja kary
                solution::clear_calls();
                solution opt_ext = pen(ff3Ta, x0, c_ex, dc_ex, epsilon, Nmax, a_mat);
                double calls_ext = solution::f_calls;
                double r_ext = norm(opt_ext.x);
                double y_ext = m2d(opt_ext.y);

                sum_ext_x1 += m2d(opt_ext.x(0));
                sum_ext_x2 += m2d(opt_ext.x(1));
                sum_ext_r += r_ext;
                sum_ext_y += y_ext;
                sum_ext_calls += calls_ext;

                // 2. Wewnętrzna funkcja kary
                solution::clear_calls();
                solution opt_int = pen(ff3Tb, x0, c_in, dc_in, epsilon, Nmax, a_mat);
                double calls_int = solution::f_calls;
                double r_int = norm(opt_int.x);
                double y_int = m2d(opt_int.y);

                sum_int_x1 += m2d(opt_int.x(0));
                sum_int_x2 += m2d(opt_int.x(1));
                sum_int_r += r_int;
                sum_int_y += y_int;
                sum_int_calls += calls_int;

                // Zapis wiersza do Tabela 1
                plik_t1 << to_csv_str(a_val) << ";"
                         << (i + 1) << ";"
                         << to_csv_str(x0_1) << ";"
                         << to_csv_str(x0_2) << ";"
                         << to_csv_str(m2d(opt_ext.x(0))) << ";"
                         << to_csv_str(m2d(opt_ext.x(1))) << ";"
                         << to_csv_str(r_ext) << ";"
                         << to_csv_str(y_ext) << ";"
                         << calls_ext << ";"
                         << to_csv_str(m2d(opt_int.x(0))) << ";"
                         << to_csv_str(m2d(opt_int.x(1))) << ";"
                         << to_csv_str(r_int) << ";"
                         << to_csv_str(y_int) << ";"
                         << calls_int << "\n";
            }

            // Zapis wiersza średnich do Tabela 2
            plik_t2 << to_csv_str(a_val) << ";"
                     << to_csv_str(sum_ext_x1 / 100.0) << ";"
                     << to_csv_str(sum_ext_x2 / 100.0) << ";"
                     << to_csv_str(sum_ext_r / 100.0) << ";"
                     << to_csv_str(sum_ext_y / 100.0) << ";"
                     << to_csv_str(sum_ext_calls / 100.0) << ";"
                     << to_csv_str(sum_int_x1 / 100.0) << ";"
                     << to_csv_str(sum_int_x2 / 100.0) << ";"
                     << to_csv_str(sum_int_r / 100.0) << ";"
                     << to_csv_str(sum_int_y / 100.0) << ";"
                     << to_csv_str(sum_int_calls / 100.0) << "\n";
        }

        plik_t1.close();
        plik_t2.close();
    }

    // ==========================================
    // CZĘŚĆ 2 - PROBLEM RZECZYWISTY
    // ==========================================

    if (1) // Rzut piłka
    {
        // Dla problemu rzeczywistego
        // stosujemy wyłącznie zewnętrzną funkcję kary.

        c_ex = 1;
        dc_ex = 2;

        epsilon = 1e-4;
        Nmax = 10000;

        // Losowanie dwóch parametrów:
        //
        // x0(0) - początkowa prędkość pozioma v0x
        // x0(1) - prędkość kątowa omega
        //
        // Oba parametry należą do przedziału [-10,10].
        x0 = matrix(2, 1);

        double v0x_start = 20 * m2d(rand_mat()) - 10;
        double omega_start = 20 * m2d(rand_mat()) - 10;
        x0(0) = v0x_start;
        x0(1) = omega_start;

        cout << "Punkt startowy:\n" << x0 << endl << endl;

        solution::clear_calls();
        opt = pen(ff3R, x0, c_ex, dc_ex, epsilon, Nmax);
        
        // Zmiana znaku wartości funkcji celu na dodatni (bo minimalizowaliśmy ujemny zasięg)
        opt.y = -opt.y;

        cout << "Wynik optymalizacji:\n" << opt << endl;

        // SYMULACJA DLA ZNALEZIONYCH PARAMETRÓW
        matrix Y0 = matrix(4, new double[4] { 0, opt.x(0), 100, 0 });
        matrix* Y = solve_ode(df3, 0, 0.01, 7, Y0, NAN, opt.x(1));

        int n = get_len(Y[0]);
        double x50_interp = 0.0;
        double xend_interp = 0.0;
        bool found50 = false;
        bool foundEnd = false;

        for (int i = 0; i < n-1; ++i)
        {

            double y1 = Y[1](i, 2);
            double y2 = Y[1](i + 1, 2);

            if (!found50 && ((y1 >= 50.0 && y2 <= 50.0) || (y1 <= 50.0 && y2 >= 50.0)))
            {
                double x1 = Y[1](i, 0);
                double x2 = Y[1](i + 1, 0);
                if (y2 != y1)
                    x50_interp = x1 + (50.0 - y1) * (x2 - x1) / (y2 - y1);
                else
                    x50_interp = x1;
                found50 = true;
            }
            if (!foundEnd && y1 >= 0.0 && y2 < 0.0)
            {
                double x1 = Y[1](i, 0);
                double x2 = Y[1](i + 1, 0);
                if (y2 != y1)
                    xend_interp = x1 + (0.0 - y1) * (x2 - x1) / (y2 - y1);
                else
                    xend_interp = x1;
                foundEnd = true;
                break;
            }

           // if (abs(Y[1](i, 2) - 50) < abs(Y[1](i50, 2) - 50))
             //   i50 = i;
            //if (Y[1](i, 2) <= 0.0)
            //{
              //  i0 = i;
                //break;
            //}
        }
        if (!foundEnd) xend_interp = Y[1](n - 1, 0);
        if (!found50)  x50_interp = Y[1](n - 1, 0);

        cout << endl << "x50 = " << x50_interp << endl;
        cout << endl << "xend = " << xend_interp << endl;

        // --- ZAPIS TABELI 3 ---
        ofstream plik_t3("tabela3.csv");
        plik_t3 << "v0x(0);ω(0);v0x*;ω*;xend*;x* dla y = 50m;Liczba wywołań funkcji celu\n";
        plik_t3 << to_csv_str(v0x_start) << ";"
                 << to_csv_str(omega_start) << ";"
                 << to_csv_str(m2d(opt.x(0))) << ";"
                 << to_csv_str(m2d(opt.x(1))) << ";"
                 << to_csv_str(xend_interp) << ";"
                 << to_csv_str(x50_interp) << ";"
                 << solution::f_calls << "\n";
        plik_t3.close();

        // --- ZAPIS SYMULACJI DO PLIKU ---
        ofstream Sout("symulacja_lab3.csv");
        Sout << "t;x;y\n";
        for (int i = 0; i < n; ++i)
        {
            Sout << to_csv_str(Y[0](i)) << ";"        // Czas t
                 << to_csv_str(Y[1](i, 0)) << ";"     // Położenie x
                 << to_csv_str(Y[1](i, 2)) << "\n";
        }
        Sout.close();

        Y[0].~matrix();
        Y[1].~matrix();
    }

    // ==========================================
    // CZĘŚĆ 3 - TEST MODELU PIŁKI
    // ==========================================

    if (0) // Test modelu
    {
        // Parametry testowe:
        //
        // v0x = 5 m/s
        // omega = 10 rad/s
        //
        // Nie wykonujemy tutaj optymalizacji.
        // Sprawdzamy wyłącznie model matematyczny.

        matrix Y0 = matrix(4, new double[4] { 0, 5, 100, 0 });

        matrix* Y = solve_ode(df3, 0, 0.01, 7, Y0, NAN, 10);

        // Zapisujemy trajektorię do pliku CSV.

        ofstream Sout("symulacja_lab3.csv");

        Sout << hcat(Y[0], Y[1]);

        Sout.close();

        Y[0].~matrix();
        Y[1].~matrix();
    }
}

void lab4()
{
	auto fmt_num = [](double val) -> string {
		if (isnan(val))
			return "Brak zbieznosci";
		ostringstream oss;
		oss << setprecision(12) << val;
		string s = oss.str();
		replace(s.begin(), s.end(), '.', ',');
		return s;
	};

	// 1. Test funkcji celu (pkt 3 konspektu)
	{
		matrix J, dJ(5, 1), theta(5, 1, 0.1);
		J = ff4R(theta);
		dJ = gf4R(theta);
		cout << "J(0.1) = " << J << endl;
		cout << "dJ(0.1) =\n" << dJ << endl;
	}

	// 2. Funkcja testowa - Tabela 1 i Tabela 2
	{
		double epsilon = 1e-3;
		int Nmax = 5000;
		double kroki[3] = { 0.05, 0.25, -0.1 };
		string nazwy_krokow[3] = { "0,05", "0,25", "zmiennokrokowa" };

		ofstream plik_t1("tabela1.csv");
		plik_t1 << "sep=;\n";
		plik_t1 << ";;;;Metoda najszybszego spadku;;;;;;Metoda gradientow sprzezonych;;;;;;Metoda Newtona;;;;;;;\n";
		plik_t1 << "Dlugosc kroku;Lp.;x1(0);x2(0);"
		        << "x1*;x2*;y*;Liczba wywolan funkcji celu;Liczba wywolan gradientu;Minimum globalne [TAK/NIE];"
		        << "x1*;x2*;y*;Liczba wywolan funkcji celu;Liczba wywolan gradientu;Minimum globalne [TAK/NIE];"
		        << "x1*;x2*;y*;Liczba wywolan funkcji celu;Liczba wywolan gradientu;Liczba wywolan hesjanu;Minimum globalne [TAK/NIE]\n";

		ofstream plik_t2("tabela2.csv");
		plik_t2 << "sep=;\n";
		plik_t2 << ";Metoda najszybszego spadku;;;;;;Metoda gradientow sprzezonych;;;;;;Metoda Newtona;;;;;;;\n";
		plik_t2 << "Dlugosc kroku;"
		        << "x1*;x2*;y*;Liczba wywolan funkcji celu;Liczba wywolan gradientu;Liczba minimow globalnych;"
		        << "x1*;x2*;y*;Liczba wywolan funkcji celu;Liczba wywolan gradientu;Liczba minimow globalnych;"
		        << "x1*;x2*;y*;Liczba wywolan funkcji celu;Liczba wywolan gradientu;Liczba wywolan hesjanu;Liczba minimow globalnych\n";

		for (int k = 0; k < 3; ++k)
		{
			double h = kroki[k];

			double s_sd_x1 = 0, s_sd_x2 = 0, s_sd_y = 0, s_sd_fc = 0, s_sd_gc = 0;
			int glob_sd = 0;

			double s_cg_x1 = 0, s_cg_x2 = 0, s_cg_y = 0, s_cg_fc = 0, s_cg_gc = 0;
			int glob_cg = 0;

			double s_nw_x1 = 0, s_nw_x2 = 0, s_nw_y = 0, s_nw_fc = 0, s_nw_gc = 0, s_nw_hc = 0;
			int glob_nw = 0;

			for (int i = 0; i < 100; ++i)
			{
				matrix x0 = 4 * rand_mat(2, 1) - 2;

				// SD
				solution::clear_calls();
				solution opt_sd = SD(ff4T, gf4T, x0, h, epsilon, Nmax);
				int fc_sd = solution::f_calls, gc_sd = solution::g_calls;
				double y_sd = m2d(opt_sd.y);
				bool g_sd = (opt_sd.flag == 1 && y_sd < 0.05);
				if (g_sd) { glob_sd++; s_sd_x1 += opt_sd.x(0); s_sd_x2 += opt_sd.x(1); s_sd_y += y_sd; s_sd_fc += fc_sd; s_sd_gc += gc_sd; }

				// CG
				solution::clear_calls();
				solution opt_cg = CG(ff4T, gf4T, x0, h, epsilon, Nmax);
				int fc_cg = solution::f_calls, gc_cg = solution::g_calls;
				double y_cg = m2d(opt_cg.y);
				bool g_cg = (opt_cg.flag == 1 && y_cg < 0.05);
				if (g_cg) { glob_cg++; s_cg_x1 += opt_cg.x(0); s_cg_x2 += opt_cg.x(1); s_cg_y += y_cg; s_cg_fc += fc_cg; s_cg_gc += gc_cg; }

				// Newton
				solution::clear_calls();
				solution opt_nw = Newton(ff4T, gf4T, Hf4T, x0, h, epsilon, Nmax);
				int fc_nw = solution::f_calls, gc_nw = solution::g_calls, hc_nw = solution::H_calls;
				double y_nw = m2d(opt_nw.y);
				bool g_nw = (opt_nw.flag == 1 && y_nw < 0.05);
				if (g_nw) { glob_nw++; s_nw_x1 += opt_nw.x(0); s_nw_x2 += opt_nw.x(1); s_nw_y += y_nw; s_nw_fc += fc_nw; s_nw_gc += gc_nw; s_nw_hc += hc_nw; }

				plik_t1 << (i == 0 ? nazwy_krokow[k] : "") << ";" << (i + 1) << ";"
				        << fmt_num(x0(0)) << ";" << fmt_num(x0(1)) << ";"
				        << fmt_num(opt_sd.x(0)) << ";" << fmt_num(opt_sd.x(1)) << ";" << fmt_num(y_sd) << ";" << fc_sd << ";" << gc_sd << ";" << (g_sd ? "TAK" : "NIE") << ";"
				        << fmt_num(opt_cg.x(0)) << ";" << fmt_num(opt_cg.x(1)) << ";" << fmt_num(y_cg) << ";" << fc_cg << ";" << gc_cg << ";" << (g_cg ? "TAK" : "NIE") << ";"
				        << fmt_num(opt_nw.x(0)) << ";" << fmt_num(opt_nw.x(1)) << ";" << fmt_num(y_nw) << ";" << fc_nw << ";" << gc_nw << ";" << hc_nw << ";" << (g_nw ? "TAK" : "NIE") << "\n";
			}

			plik_t2 << nazwy_krokow[k] << ";"
			        << (glob_sd > 0 ? fmt_num(s_sd_x1 / glob_sd) : "-") << ";"
			        << (glob_sd > 0 ? fmt_num(s_sd_x2 / glob_sd) : "-") << ";"
			        << (glob_sd > 0 ? fmt_num(s_sd_y / glob_sd) : "-") << ";"
			        << (glob_sd > 0 ? fmt_num(s_sd_fc / glob_sd) : "-") << ";"
			        << (glob_sd > 0 ? fmt_num(s_sd_gc / glob_sd) : "-") << ";" << glob_sd << ";"
			        << (glob_cg > 0 ? fmt_num(s_cg_x1 / glob_cg) : "-") << ";"
			        << (glob_cg > 0 ? fmt_num(s_cg_x2 / glob_cg) : "-") << ";"
			        << (glob_cg > 0 ? fmt_num(s_cg_y / glob_cg) : "-") << ";"
			        << (glob_cg > 0 ? fmt_num(s_cg_fc / glob_cg) : "-") << ";"
			        << (glob_cg > 0 ? fmt_num(s_cg_gc / glob_cg) : "-") << ";" << glob_cg << ";"
			        << (glob_nw > 0 ? fmt_num(s_nw_x1 / glob_nw) : "-") << ";"
			        << (glob_nw > 0 ? fmt_num(s_nw_x2 / glob_nw) : "-") << ";"
			        << (glob_nw > 0 ? fmt_num(s_nw_y / glob_nw) : "-") << ";"
			        << (glob_nw > 0 ? fmt_num(s_nw_fc / glob_nw) : "-") << ";"
			        << (glob_nw > 0 ? fmt_num(s_nw_gc / glob_nw) : "-") << ";"
			        << (glob_nw > 0 ? fmt_num(s_nw_hc / glob_nw) : "-") << ";" << glob_nw << "\n";
		}
		plik_t1.close();
		plik_t2.close();
		cout << "Zapisano tabela1.csv oraz tabela2.csv\n";

		// Trajektorie dla jednego punktu startowego (do 6 wykresow)
		matrix x0_w(2, new double[2] { 1.5, 1.5 });
		vector<pair<double, double>> traj[3][3];
		size_t max_it = 0;

		for (int k = 0; k < 3; ++k)
		{
			double h = kroki[k];
			for (int m = 0; m < 3; ++m)
			{
				solution::clear_calls();
				solution X0(x0_w), X1, h_opt;
				matrix d(2, 1), P(2, 2);
				traj[m][k].push_back({ X0.x(0), X0.x(1) });
				if (m == 1) d = -X0.grad(gf4T);

				while (true)
				{
					if (m == 0) d = -X0.grad(gf4T);
					else if (m == 2) d = -inv(X0.hess(Hf4T)) * X0.grad(gf4T);

					if (h < 0)
					{
						P.set_col(X0.x, 0);
						P.set_col(d, 1);
						double* ab = expansion(ff4T, 0, 1, 1.2, Nmax, NAN, P);
						h_opt = golden(ff4T, ab[0], ab[1], epsilon, Nmax, NAN, P);
						delete[] ab;
						X1.x = X0.x + h_opt.x * d;
					}
					else
						X1.x = X0.x + h * d;

					traj[m][k].push_back({ X1.x(0), X1.x(1) });

					if (norm(X1.x - X0.x) < epsilon || solution::f_calls > Nmax || solution::g_calls > Nmax || solution::H_calls > Nmax)
						break;

					if (m == 1)
					{
						matrix g1 = X1.grad(gf4T);
						double old_n = norm(X0.g);
						if (old_n == 0.0) break;
						d = -g1 + (pow(norm(g1), 2) / pow(old_n, 2)) * d;
					}
					X0 = X1;
				}
				if (traj[m][k].size() > max_it) max_it = traj[m][k].size();
			}
		}

		ofstream plik_w("wykresy_trajektorie.csv");
		plik_w << "sep=;\n";
		plik_w << ";Metoda najszybszego spadku;;;;;;Metoda gradientow sprzezonych;;;;;;Metoda Newtona;;;;;;\n";
		plik_w << "Nr iteracji;0,05;;0,25;;M. zk.;;0,05;;0,25;;M. zk.;;0,05;;0,25;;M. zk.;\n";
		plik_w << ";x1*;x2*;x1*;x2*;x1*;x2*;x1*;x2*;x1*;x2*;x1*;x2*;x1*;x2*;x1*;x2*;x1*;x2*\n";

		for (size_t r = 0; r < max_it; ++r)
		{
			plik_w << r;
			for (int m = 0; m < 3; ++m)
			{
				for (int k = 0; k < 3; ++k)
				{
					if (r < traj[m][k].size())
						plik_w << ";" << fmt_num(traj[m][k][r].first) << ";" << fmt_num(traj[m][k][r].second);
					else
						plik_w << ";;";
				}
			}
			plik_w << "\n";
		}
		plik_w.close();
		cout << "Zapisano wykresy_trajektorie.csv\n";
	}

	// 3. Regresja liniowa (problem rzeczywisty) - Tabela 3 i wykresy
	{
		double epsilon = 1e-2, h = -0.1;
		int Nmax = 50000;

		matrix X(5, 100), Y(1, 100);
		ifstream Sin("XData.txt");
		Sin >> X;
		Sin.close();
		Sin.open("YData.txt");
		Sin >> Y;
		Sin.close();

		ofstream plik_t3("tabela3.csv");
		plik_t3 << "sep=;\n";
		plik_t3 << ";;;;;;Metoda najszybszego spadku;;;;;;;;;Metoda gradientow sprzezonych;;;;;;;;;\n";
		plik_t3 << "Lp.;theta0(0);theta1(0);theta2(0);theta3(0);theta4(0);"
		        << "theta0*;theta1*;theta2*;theta3*;theta4*;J*;MAE;Liczba wywolan funkcji celu;Liczba wywolan gradientu;"
		        << "theta0*;theta1*;theta2*;theta3*;theta4*;J*;MAE;Liczba wywolan funkcji celu;Liczba wywolan gradientu\n";

		matrix best_sd(5, 1), best_cg(5, 1);
		double best_mae_sd = 1e15, best_mae_cg = 1e15;

		for (int p = 0; p < 10; ++p)
		{
			matrix x0 = rand_mat(5, 1);

			// SD
			string sd_str = "";
			try
			{
				solution::clear_calls();
				solution opt_sd = SD(ff4R, gf4R, x0, h, epsilon, Nmax);
				int fc_sd = solution::f_calls, gc_sd = solution::g_calls;
				matrix h_sd = trans(opt_sd.x) * X;
				double mae_sd = 0;
				for (int i = 0; i < 100; ++i)
					mae_sd += abs(m2d(h_sd(0, i) - Y(0, i)));
				mae_sd /= 100.0;
				if (mae_sd < best_mae_sd) { best_mae_sd = mae_sd; best_sd = opt_sd.x; }

				sd_str = fmt_num(opt_sd.x(0)) + ";" + fmt_num(opt_sd.x(1)) + ";" + fmt_num(opt_sd.x(2)) + ";" + fmt_num(opt_sd.x(3)) + ";" + fmt_num(opt_sd.x(4)) + ";"
				       + fmt_num(m2d(opt_sd.y)) + ";" + fmt_num(mae_sd) + ";" + to_string(fc_sd) + ";" + to_string(gc_sd);
			}
			catch (...)
			{
				sd_str = "Brak zbieznosci;Brak zbieznosci;Brak zbieznosci;Brak zbieznosci;Brak zbieznosci;Brak zbieznosci;Brak zbieznosci;" + to_string(solution::f_calls) + ";" + to_string(solution::g_calls);
			}

			// CG
			string cg_str = "";
			try
			{
				solution::clear_calls();
				solution opt_cg = CG(ff4R, gf4R, x0, h, epsilon, Nmax);
				int fc_cg = solution::f_calls, gc_cg = solution::g_calls;
				matrix h_cg = trans(opt_cg.x) * X;
				double mae_cg = 0;
				for (int i = 0; i < 100; ++i)
					mae_cg += abs(m2d(h_cg(0, i) - Y(0, i)));
				mae_cg /= 100.0;
				if (mae_cg < best_mae_cg) { best_mae_cg = mae_cg; best_cg = opt_cg.x; }

				cg_str = fmt_num(opt_cg.x(0)) + ";" + fmt_num(opt_cg.x(1)) + ";" + fmt_num(opt_cg.x(2)) + ";" + fmt_num(opt_cg.x(3)) + ";" + fmt_num(opt_cg.x(4)) + ";"
				       + fmt_num(m2d(opt_cg.y)) + ";" + fmt_num(mae_cg) + ";" + to_string(fc_cg) + ";" + to_string(gc_cg);
			}
			catch (...)
			{
				cg_str = "Brak zbieznosci;Brak zbieznosci;Brak zbieznosci;Brak zbieznosci;Brak zbieznosci;Brak zbieznosci;Brak zbieznosci;" + to_string(solution::f_calls) + ";" + to_string(solution::g_calls);
			}

			plik_t3 << (p + 1) << ";"
			        << fmt_num(x0(0)) << ";" << fmt_num(x0(1)) << ";" << fmt_num(x0(2)) << ";" << fmt_num(x0(3)) << ";" << fmt_num(x0(4)) << ";"
			        << sd_str << ";" << cg_str << "\n";
		}
		plik_t3.close();
		cout << "Zapisano tabela3.csv\n";

		matrix h_best_sd = trans(best_sd) * X;
		matrix h_best_cg = trans(best_cg) * X;
		ofstream Sout("lab4Wyniki.csv");
		Sout << "sep=;\n";
		Sout << "h [100m];v pomiar [m/s];Model h_theta(x) - SD;Model h_theta(x) - CG\n";
		for (int i = 0; i < 100; ++i)
			Sout << fmt_num(X(1, i)) << ";" << fmt_num(Y(0, i)) << ";"
			     << fmt_num(h_best_sd(0, i)) << ";" << fmt_num(h_best_cg(0, i)) << "\n";
		Sout.close();
		cout << "Zapisano lab4Wyniki.csv\n";
	}
	solution::clear_calls();
}

void lab4Generate()
{
	char z;
	cout << "Czy na pewno chcesz generowac nowe dane uczace [t/n]? Stare zostana nadpisane!" << endl;
	cin >> z;
	if (z != 't')
	{
		cout << "Nie generuje nowych danych." << endl;
		return;
	}
	cout << "Generuje nowe dane." << endl;
	double hmin = 1, dh = 1, hmax = 100;
	int m = static_cast<int>(floor((hmax - hmin) / dh) + 1);
	matrix h(m, 1, hmin);
	for (int i = 1; i < m; ++i)
		h(i) = h(i - 1) + dh;
	int n = 4;
	matrix X(n + 1, m);
	matrix Y(1, m);
	matrix* y, y0(2, 1);
	for (int i = 0; i < m; ++i)
	{
		X(0, i) = 1;
		X(1, i) = h(i) / hmax;
		for (int j = 2; j < n + 1; ++j)
			X(j, i) = pow(X(1, i), j);
		y0(0) = h(i);
		y = solve_ode(df4, 0, 0.005, ceil(h(i) / 20) + 4, y0);
		int yn = get_len(y[0]);
		for (int j = 0; j <= yn; ++j)
		{
			if (y[1](j, 0) < 0)
			{
				Y(0, i) = abs(y[1](j, 1)) + 0.05 * m2d(randn_mat()) * abs(y[1](j, 1));
				break;
			}
		}
		y[0].~matrix();
		y[1].~matrix();
	}
	ofstream Sout("lab4Dane.csv");
	Sout << hcat(trans(get_row(X, 1)), trans(Y)) << endl;
	Sout.close();
	Sout.open("XData.txt");
	Sout << X;
	Sout.close();
	Sout.open("YData.txt");
	Sout << Y;
	Sout.close();
}


void lab5()
{
    matrix x0(2, 1);
    double epsilon, w;
    int Nmax;
    solution opt;

    if (1) // Funkcja testowa (Tabela 1 - wspólne x1(0), x2(0) raz na wiersz)
    {
        matrix ud(2, 1);
        double a_tab[3] = { 1, 10, 100 };
        epsilon = 1e-4;
        Nmax = 5000;
        int n = 101;
        int i;

        matrix Tab1(n, 19); // w, Lp., x1(0), x2(0) + 3 * (x1*, x2*, f1*, f2*, f_calls)

        for (w = 0, i = 0; i < n; w += 1.0 / (n - 1), ++i)
        {
            x0 = 20 * rand_mat(2, 1) - 10;

            Tab1(i, 0) = w;
            Tab1(i, 1) = i + 1;
            Tab1(i, 2) = x0(0); // wspólne x1(0)
            Tab1(i, 3) = x0(1); // wspólne x2(0)

            for (int ia = 0; ia < 3; ++ia)
            {
                double a = a_tab[ia];
                int col_offset = 4 + ia * 5;

                ud(0) = w;
                ud(1) = a;

                solution::clear_calls();
                opt = Powell(ff5T, x0, epsilon, Nmax, ud);

                Tab1(i, col_offset + 0) = opt.x(0);
                Tab1(i, col_offset + 1) = opt.x(1);
                Tab1(i, col_offset + 2) = opt.y(0);
                Tab1(i, col_offset + 3) = opt.y(1);
                Tab1(i, col_offset + 4) = solution::f_calls;

                solution::clear_calls();
            }
        }

        ofstream Sout1("tabela1.csv");
        Sout1 << "w;Lp.;x1(0);x2(0);"
              << "x1*;x2*;f1*;f2*;f_calls;"
              << "x1*;x2*;f1*;f2*;f_calls;"
              << "x1*;x2*;f1*;f2*;f_calls\n";
        for (int r = 0; r < n; ++r)
        {
            for (int c = 0; c < 19; ++c)
            {
                if (c == 1 || c == 8 || c == 13 || c == 18)
                    Sout1 << static_cast<int>(Tab1(r, c));
                else
                    Sout1 << to_csv_str(Tab1(r, c));

                if (c < 18) Sout1 << ";";
            }
            Sout1 << "\n";
        }
        Sout1.close();
    }

    if (1) // Belka (Tabela 2)
    {
        epsilon = 1e-5;
        Nmax = 10000;
        int n = 101;
        matrix XYOpt(n, 9); // w, l(0), d(0), l*, d*, masa*, ugiecie*, naprezenie*, f_calls
        const double P = 2000.0;
        const double pi = 3.14159265358979323846;
        int i;

        for (w = 0, i = 0; i < n; w += 1.0 / (n - 1), ++i)
        {
            x0(0) = 0.8 * m2d(rand_mat()) + 0.2;
            x0(1) = 0.04 * m2d(rand_mat()) + 0.01;
            cout << w << endl;

            solution::clear_calls();
            opt = Powell(ff5R, x0, epsilon, Nmax, w);

            double l_opt = opt.x(0); // [m]
            double d_opt = opt.x(1); // [m]
            double sigma_MPa = ((32.0 * P * l_opt) / (pi * pow(d_opt, 3))) / 1e6; // [MPa]

            XYOpt(i, 0) = w;
            XYOpt(i, 1) = x0(0) * 1000.0;      // l(0) [mm]
            XYOpt(i, 2) = x0(1) * 1000.0;      // d(0) [mm]
            XYOpt(i, 3) = l_opt * 1000.0;      // l* [mm]
            XYOpt(i, 4) = d_opt * 1000.0;      // d* [mm]
            XYOpt(i, 5) = opt.y(0);            // masa* [kg]
            XYOpt(i, 6) = opt.y(1) * 1000.0;   // ugiecie* [mm]
            XYOpt(i, 7) = sigma_MPa;           // naprezenie* [MPa]
            XYOpt(i, 8) = solution::f_calls;   // Liczba wywołań funkcji celu

            solution::clear_calls();
        }

        ofstream Sout("BeamOut.csv");
        Sout << "w;l(0) [mm];d(0) [mm];l* [mm];d* [mm];masa* [kg];ugiecie* [mm];naprezenie* [Mpa];Liczba wywolan funkcji celu\n";
        for (int r = 0; r < n; ++r)
        {
            for (int c = 0; c < 9; ++c)
            {
                if (c == 8)
                    Sout << static_cast<int>(XYOpt(r, c));
                else
                    Sout << to_csv_str(XYOpt(r, c));

                if (c < 8) Sout << ";";
            }
            Sout << "\n";
        }
        Sout.close();
    }
    if (0) // Test
    {
        x0(0) = 0.5;
        x0(1) = 0.025;
        matrix T = ff5R(x0);
        cout << T << endl;
    }
}

void lab6()
{
    double epsilon;
    int Nmax;
    matrix lb, ub, sigma0;
    solution opt;
    if (1) // Funkcja testowa
    {
        epsilon = 1e-2;
        Nmax = 10000;
        lb = matrix(2, 1, -5);
        ub = matrix(2, 1, 5);
        sigma0 = matrix(2, 1, 100);
        cout << sigma0 << endl << endl;
        opt = EA(ff6T, 2, lb, ub, 20, 40, sigma0, epsilon, Nmax);
        cout << opt << endl << endl;
        solution::clear_calls();
    }
    solution opt_real;
    if (1) // Identyfikacja
    {
        Nmax = 5000;
        epsilon = 1e-4;
        lb = matrix(2, 1, 0.1);
        ub = matrix(2, 1, 3);
        sigma0 = matrix(2, 1, 1);
        opt = EA(ff6R, 2, lb, ub, 20, 40, matrix(2, 1, 1), epsilon, Nmax);
        opt_real = opt;
        cout << opt << endl << endl;

        ofstream f3("tabela3_lab6.csv");
        f3 << "b1;b2;y;f_calls;flag\n";
        f3 << opt.x(0, 0) << ";" << opt.x(1, 0) << ";"
           << m2d(opt.y) << ";" << solution::f_calls << ";" << opt.flag << "\n";
        f3.close();

        solution::clear_calls();
    }
    ofstream f1("tabela1_lab6.csv");
    f1 << "sigma0;run;x1;x2;y;f_calls;flag\n";

    ofstream f2("tabela2_lab6.csv"); 
    f2 << "sigma0;liczba_min_glob;sr_x1;sr_x2;sr_y;sr_f_calls\n";

    double sigmas[] = { 0.01, 0.1, 1.0, 10.0, 100.0 };
    for (double s0 : sigmas)
    {
        sigma0 = matrix(2, 1, s0);
        int cnt = 0;
        double sum_x1 = 0, sum_x2 = 0, sum_y = 0, sum_fc = 0;

        for (int run = 1; run <= 100; ++run)
        {
            opt = EA(ff6T, 2, lb, ub, 20, 40, sigma0, epsilon, Nmax);
            f1 << s0 << ";" << run << ";"
            << opt.x(0, 0) << ";" << opt.x(1, 0) << ";"
            << m2d(opt.y) << ";" << solution::f_calls << ";" << opt.flag << "\n";

            if (opt.flag == 1) 
            {
                ++cnt;
                sum_x1 += opt.x(0, 0);
                sum_x2 += opt.x(1, 0);
                sum_y += m2d(opt.y);
                sum_fc += solution::f_calls;
            }

            solution::clear_calls();
        }
        if (cnt > 0)
            f2 << s0 << ";" << cnt << ";" << (sum_x1 / cnt) << ";" << (sum_x2 / cnt) << ";" << (sum_y / cnt) << ";" << (sum_fc / cnt) << "\n";
        else
            f2 << s0 << ";0;BRAK;BRAK;BRAK;BRAK\n";
    }
    f1.close();
    f2.close();

    matrix b_opt(2, new double[2] { opt_real.x(0, 0), opt_real.x(1, 0) });
    matrix Y0(4, new double[4] { 0, 0, 0, 0 });
    matrix* Y_sym = solve_ode(df6, 0, 0.1, 100, Y0, NAN, b_opt);

    ofstream fsim("symulacja_lab6.csv");
    fsim << "t;x1_sym;x2_sym\n";
    int n = get_len(Y_sym[0]);
    for (int i = 0; i < n; ++i)
        fsim << Y_sym[0](i) << ";" << Y_sym[1](i, 0) << ";" << Y_sym[1](i, 2) << "\n";
    fsim.close();
}

void lab6Generate()
{
    char z;
    cout << "Czy na pewno chcesz generowac nowe dane uczace [t/n]? Stare zostana nadpisane!" << endl;
    cin >> z;
    if (z != 't')
    {
        cout << "Nie generuje nowych danych." << endl;
        return;
    }
    cout << "Generuje nowe dane." << endl;
    matrix b = matrix(2, new double[2] {0.75, 1.25});
    matrix Y0(4, new double[4] { 0, 0, 0, 0 });
    matrix* Y = solve_ode(df6, 0, 0.1, 100, Y0, NAN, b);
    int n = get_len(Y[0]);
    ofstream Sout("lab6Dane.csv");
    matrix X(n, 3);
    X.set_col(Y[0], 0);
    X.set_col(Y[1][0], 1);
    X.set_col(Y[1][2], 2);
    Sout << X;
    Sout.close();
    if (1)
    {
        X = matrix(n, 2);
        X.set_col(Y[1][0], 0);
        X.set_col(Y[1][2], 1);
        Sout.open("polozenia.txt");
        Sout << X;
        Sout.close();
    }
    Y[0].~matrix();
    Y[1].~matrix();
}
