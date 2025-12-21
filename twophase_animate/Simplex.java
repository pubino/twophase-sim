package twophase_animate;

import java.awt.*;
import java.awt.event.*;
import java.applet.*;
import java.awt.image.*;
import java.util.*;
import java.io.*;
import java.net.*;
import java.text.*;

import myutil.*;
import myutil.Format;

public class Simplex extends Applet implements ActionListener
{
    Button solveButton, stopButton;
    Choice ANIMATE;
    Choice FILENAME;
    TextField STRENGTH;
    TextArea outputArea;
    URL codebase;

    SimplexCanvas ac;

        public static void main(String[] args) {
                new AppletFrame(new Simplex(), 620, 950);
        }

    public void init()
    {
	try {
	    codebase = getCodeBase();
	} catch (NullPointerException e) {
	    codebase = null;  // Running standalone
	}
        setLayout(new FlowLayout(FlowLayout.LEFT));
        setBackground(Color.gray);

        ANIMATE = new Choice();
	//ANIMATE.setFont(new Font("Helvetica", Font.BOLD,12));
	ANIMATE.addItem("Every Iteration");
	ANIMATE.addItem("Every m-th Iteration");
	STRENGTH = new TextField("10.0", 5);
	FILENAME = new Choice();
	//FILENAME.setFont(new Font("Helvetica", Font.BOLD,12));
	FILENAME.addItem("house.data");
	FILENAME.addItem("struct1.data");
	FILENAME.addItem("struct6.data");
	FILENAME.addItem("struct6a.data");
	FILENAME.addItem("struct8.data");
	FILENAME.addItem("bridge.data");
	FILENAME.addItem("bridge2.data");
	FILENAME.addItem("bridge3.data");

        GridPanel gp = new GridPanel();

        gp.add(new Label("Show:"), 1,1); gp.add(ANIMATE, 2,1);
        gp.add(new Label("Strength:"), 3,1); gp.add(STRENGTH, 4,1);
        gp.add(new Label("File Name:"), 5,1); gp.add(FILENAME, 6,1);
        gp.add(solveButton = new Button("Solve"),1,2);
        gp.add(stopButton = new Button("Stop"), 2,2);
        add(gp);

	solveButton.addActionListener(this);
	stopButton.addActionListener(this);

        ac = new SimplexCanvas(this);
        add(ac);
        ac.setSize(600,600);

        outputArea = new TextArea("", 8, 70, TextArea.SCROLLBARS_VERTICAL_ONLY);
        outputArea.setEditable(false);
        outputArea.setFont(new Font("Monospaced", Font.PLAIN, 12));
        add(outputArea);

        validate();
        setVisible(true);
    }

    void clearOutput() {
        outputArea.setText("");
    }

    void appendOutput(String text) {
        outputArea.append(text + "\n");
    }

    public void stop()
    {
	ac.stop();
    }

    public void actionPerformed(ActionEvent e)
    {
	    double strength;
            if (e.getSource() == solveButton) {
		clearOutput();
		ac.stop();
    		ac.start();
            } else if ( e.getSource() == stopButton) {
    		ac.stop();
            }
    }

    /*
    public void itemStateChanged(ItemEvent e) {
	    if (e.getSource() instanceof Choice) {
		Choice source = (Choice) e.getSource();
		if (source == FILENAME) {
		    filename = FILENAME.getSelectedItem();
		} else
		if (source == ANIMATE) {
		    animate_freq = ANIMATE.getSelectedItem();
		} 
	    }
    }
    */
}

class SimplexCanvas extends Canvas implements Runnable
{
    int nmembers, njoints;
    int[] endpt1, endpt2;
    double[] xcoord, ycoord, force;
    double[] obj;     /* objective in LP                       */
    double radius;
    String animate_freq;
    double strength;
    double objval;

    String filename;

    int   m;          /* number of balance equations = 2*njoints - 3   */
    int   n; 	 /* number of variables = 2*nmembers      */
    int   nz;         /* number of nonzeros in const. matrix   */
    int[] ia;         /* row indices of sparse matrix          */
    int[] ka;         /* new column pointers for sparse matrix */
    int   load_joint;

    double[] a;       /* data values in sparse matrix          */
    double[] rhs;     /* right-hand side in LP                 */
    double   xload;   /* x comp of load on designated joint    */
    double   yload;   /* y comp of load on designated joint    */
    double   wt;      /* minimum weight                        */

    Simplex parent;
    int paint_flag=0;
    Graphics g;

    URL codebase;

    public SimplexCanvas(Simplex parent)
    {
	this.parent = parent;
	paint_flag=0;
    }

    private volatile Thread animate;
    private boolean ginited=false;

    public void start()
    {
	animate_freq = parent.ANIMATE.getSelectedItem();
	strength = SL.atof(parent.STRENGTH.getText());
	filename = parent.FILENAME.getSelectedItem();
	codebase = parent.codebase;

        genprob(strength, filename);

	animate = new Thread( this );
	animate.start();
    }

    public void stop()
    {
            if (animate != null) {
                animate = null;
            }
            E_d=null;  /* Eta file; new column location */
            E=null;    /* Eta file - values (sparse matrix) */
            iE=null;    /* Eta file - row indices */
            kE=null;    /* Eta file - column start positions */
            e_iter = 0; /* num of iters since last refactorization */
            enz=0;
        
            kL =null; iL =null;
            kLt=null; iLt=null;
            kU =null; iU =null;
            kUt=null; iUt=null;
            colperm=null; icolperm=null; rowperm=null; irowperm=null;
            L=null; Lt=null; U=null; Ut=null; diagU=null;
    }

    public void run()
    {
       int   i, j, k;    /* loop indices                          */
       int   i1, i2, jj;

       /*******************************************************************
       *   Solve LP
       *******************************************************************/

       solver(m,n,nz,ia,ka,a,rhs,obj,force);

       /*******************************************************************
       *   Compute total weight
       *******************************************************************/

       wt = 0.0;
       for (jj=0; jj<n; jj++) {
          wt += obj[jj]*force[jj];
       }
       wt *= -1;
       parent.appendOutput("Minimum Weight = "+Format.floating(12,5,wt));
       parent.appendOutput("");

       /*******************************************************************
       *   Print solution
       *******************************************************************/

       for (j=0; j<nmembers; j++) {
          parent.appendOutput(
              "force["+
              Format.floating(3,0,endpt1[j])+"]["+
              Format.floating(3,0,endpt2[j])+"] = "+
              Format.floating(10,5,force[2*j]-force[2*j+1]));
       }
       animate = null;
    }

    public void paint (Graphics g) 
    {
      int i;
      if (paint_flag == 1) {

	g = getGraphics();
	GL.ginit(g, getSize().width, getSize().height, this, true);
	radius = setup_display(njoints,nmembers,xcoord,ycoord,obj);

	GL.color(Color.black);
	GL.clear();

        draw_arcs ( nmembers,endpt1,endpt2,xcoord,ycoord,force,100 );
        draw_nodes( njoints, xcoord, ycoord, radius );
	GL.color(Color.yellow);
        for (i=2; i<njoints; i++) {
           if ( rhs[ i-2 ] != 0.0 || rhs[ njoints+i-4 ] != 0.0 ) {
              draw_node ( xcoord, ycoord, i, radius );
           }
        }
        GL.color(Color.magenta); draw_node ( xcoord, ycoord, 0, radius );
        GL.color(Color.magenta); draw_node ( xcoord, ycoord, 1, radius );
        GL.swapbuffers();
      } else
      if (paint_flag == 2) {
	GL.color(Color.black);  GL.clear();
	draw_arcs(nmembers, endpt1, endpt2, xcoord, ycoord, force, strength);
	GL.color(Color.yellow);  
	for (i=2; i<njoints; i++) {
	  if ( rhs[ i-2 ] != 0.0 || rhs[ njoints+i-4 ] != 0.0 ) {
	    draw_node ( xcoord, ycoord, i, radius );
	  }
	}
	GL.color(Color.magenta); draw_node ( xcoord, ycoord, 0, radius );
	GL.color(Color.magenta); draw_node ( xcoord, ycoord, 1, radius );
	GL.color(Color.white);
	GL.drawString("obj: "+Format.floating(10,3,objval),
		    0,0,"LEFT","BOTTOM");
        GL.swapbuffers();
      }
    }

    static final double EPSILON = 1.0e-7;
    static final double EPSSOL = 1.0e-5;
    static final int NZ = 80;     /* threshold for printing details        */
    static final double MARGIN = 0.25;/* % tolerance in window coordinates */
    static final double BIGM = 999999.99;     /* a large value             */

    double MAX(double x,double y) {return x > y ? x : y;}
    double MIN(double x,double y) {return x > y ? y : x;}
    double ABS(double x)          {return x > 0 ? x : -x;}

    /**********************************************************************
    *                     Set Up Problem
    **********************************************************************/

    void genprob(double strength, String filename)
    {
       int   i, j, k;    /* loop indices                          */
       int   i1, i2, jj;

       this.strength = strength;

       /*******************************************************************
       *   First read in the x and y coords for each joint
       *******************************************************************/

       DataInputStream in;
       try {
           // Try loading from classpath first (for JAR deployment)
           InputStream is = getClass().getResourceAsStream("/twophase_animate/" + filename);
           if (is == null) {
               // Fall back to URL loading (for applet deployment)
               URL url = new URL(codebase + "data/" + filename);
               is = url.openStream();
           }
           in = new DataInputStream(is);
       }
       catch (Exception e) {
            System.err.println("File not found: " + filename);
            return;
       }

       njoints = FileIO.readInt(in);
       xcoord = new double[njoints];
       ycoord = new double[njoints];

       for ( i=0; i<njoints; i++ ) {
	  xcoord[i] = FileIO.readDouble(in);
	  ycoord[i] = FileIO.readDouble(in);
       }
         
       /*******************************************************************
       *   Then read in the two endpoints of each member.
       *
       *   Note: It would be smart to hash each endpoint pair and check 
       *         for duplicates as pairs are read in, but we leave this
       *         to future improvements.
       *******************************************************************/

       nmembers = FileIO.readInt(in);
       endpt1 = new int[nmembers];
       endpt2 = new int[nmembers];

       for ( j=0; j<nmembers; j++ ) {
          endpt1[j] = FileIO.readInt(in);
          endpt2[j] = FileIO.readInt(in);
       }

       /*******************************************************************
       *   Initialize size of LP
       *******************************************************************/

       m  = 2*njoints-4;
       n  = 2*nmembers;
       nz = 4*n;             /* This is over-kill. Will tighten up later */
    
       /*******************************************************************
       *   If data set is small, echo input
       *******************************************************************/
    
       if (nz<NZ) {
          System.out.println("Joints:");
          System.out.println("   i    xcoord   ycoord");
          for ( i=0; i<njoints; i++ ) {
             System.out.println(
		 Format.floating(4,0,i)+" "+
		 Format.floating(7,3,xcoord[i])+" "+
		 Format.floating(7,3,ycoord[i]));
          }
          System.out.println("Members:");
          System.out.println("   endpt1   endpt2");
          for ( j=0; j<nmembers; j++ ) {
             System.out.println(
		 Format.floating(6,0,endpt1[j])+" "+
		 Format.floating(8,0,endpt2[j]));
          }
       }

       /*******************************************************************
       *   Initialize right hand size of LP
       *******************************************************************/

       rhs = new double[m];
       for (i=0; i<m; i++) {rhs[i] = 0;}
       if (nz<NZ) System.out.println("Load:");

       int nloads = FileIO.readInt(in);
       for (i=0; i<nloads; i++) {
	  load_joint = FileIO.readInt(in);
	  xload = FileIO.readDouble(in);
	  yload = FileIO.readDouble(in);
          rhs[ load_joint-2 ]         = -xload;
          rhs[ njoints+load_joint-4 ] = -yload;
          if (nz<NZ) System.out.println(
			 " ("+Format.floating(10,5,xload)+
			 ", "+Format.floating(10,5,yload)+
			 ") on joint "+Format.floating(5,0,load_joint));
       }
    
       /*******************************************************************
       *   Initialize objective
       *******************************************************************/

       obj = new double[n+m];
       jj = 0;
       for ( j=0; j<nmembers; j++ ) {
          i1 = endpt1[j];
          i2 = endpt2[j];
          obj[jj] = Math.sqrt(
		      sq( xcoord[i1]-xcoord[i2] ) + 
		      sq( ycoord[i1]-ycoord[i2] )
		      );
          obj[jj+1] = obj[jj];
          jj += 2;
       }

       /*******************************************************************
       *   Allocate space for constraint matrix
       *******************************************************************/
    
       ka = new int[m+n+1];
       ia = new int[m+nz];
        a = new double[m+nz];
    
       /*******************************************************************
       *   Initialize constraint matrix
       *******************************************************************/
    
       k = 0;
       ka[0] = 0;
       jj = 0;
       for ( j=0; j<nmembers; j++ ) {
        i1 = endpt1[j];
        i2 = endpt2[j];
    
        if(i1>1){ia[k]=i1-2;        a[k]= (xcoord[i2]-xcoord[i1])/obj[jj];k++;}
        if(i2>1){ia[k]=i2-2;        a[k]= (xcoord[i1]-xcoord[i2])/obj[jj];k++;}
        if(i1>1){ia[k]=i1+njoints-4;a[k]= (ycoord[i2]-ycoord[i1])/obj[jj];k++;}
        if(i2>1){ia[k]=i2+njoints-4;a[k]= (ycoord[i1]-ycoord[i2])/obj[jj];k++;}
        jj ++;
        ka[jj] = k;
    
        if(i1>1){ia[k]=i1-2;        a[k]= -(xcoord[i2]-xcoord[i1])/obj[jj];k++;}
        if(i2>1){ia[k]=i2-2;        a[k]= -(xcoord[i1]-xcoord[i2])/obj[jj];k++;}
        if(i1>1){ia[k]=i1+njoints-4;a[k]= -(ycoord[i2]-ycoord[i1])/obj[jj];k++;}
        if(i2>1){ia[k]=i2+njoints-4;a[k]= -(ycoord[i1]-ycoord[i2])/obj[jj];k++;}
        jj ++;
        ka[jj] = k;
       }
       nz = ka[jj];

       a  = (double[] ) Memory.alloc(a, m+nz);
       ia = (int[] )    Memory.alloc(ia, m+nz); 
    
       /*******************************************************************
       *   Check LP if problem is small
       *******************************************************************/

       if (nz < NZ) {
          System.out.println("A matrix:");
          for (jj=0; jj<n; jj++) {
             for (k=ka[jj]; k<ka[jj+1]; k++) {
	        System.out.println("  a["+
		    Format.floating(3,0,ia[k])+"]["+
		    Format.floating(3,0,jj)+"] = "+
		    Format.floating(12,5,a[k]));
             }
          }
          System.out.println("rhs:");
          for (i=0; i<m; i++) { System.out.println( "  "+rhs[i]); }
          System.out.println("obj:");
          for (jj=0; jj<n; jj++) { System.out.println( "  "+obj[jj]); }
       }

       /*******************************************************************
       *   Allocation storage for solution vector
       *******************************************************************/

       force = new double[m+n];
       for (j=0; j<n; j++) {force[j] = 0;}

       /*******************************************************************
       *   Set up graphics window
       *******************************************************************/

       radius = setup_display( njoints, nmembers, xcoord, ycoord, obj );

       /*******************************************************************
       *   Display all possibilities
       *******************************************************************/

       for (j=0; j<nmembers; j++) {
          force[2*j] = 1.0;
       }

       paint_flag = 1;
       paint(g);
    }

    /**********************************************************************
    *                      Draw the Load
    **********************************************************************/

    void draw_node ( 
       double[] x, 
       double[] y, 
       int    load_joint, 
       double radius 
    )
    {
       GL.circf( x[load_joint], y[load_joint], radius );
    }

    /**********************************************************************
    *                      Draw the Joints
    **********************************************************************/

    void draw_nodes( 
       int njoints, 
       double[] x, 
       double[] y, 
       double radius 
    )
    {
       int i;
    
       GL.color(Color.blue);
       for (i=0; i<njoints; i++) {
          GL.circf( x[i], y[i], radius );
       }
    }
    
    /**********************************************************************
    *            Draw the members with the correct thickness
    **********************************************************************/
    
    void draw_arcs ( 
       int nmembers, 
       int[] endpt1, 
       int[] endpt2, 
       double[] x, 
       double[] y, 
       double[] force,
       double strength
    )
    {
       int i1, i2, j, color_indx;
       double wid, max_wid, tot_force;
    
       max_wid=0.0;
       for (j=0; j<nmembers; j++) {
          if ( ABS(force[2*j] - force[2*j+1]) > max_wid ) 
	     max_wid = ABS(force[2*j] - force[2*j+1]);
       }
       max_wid = Math.sqrt(max_wid);
    
       for (j=0; j<nmembers; j++) {
          tot_force = ABS(force[2*j]) + ABS(force[2*j+1]);
          wid = Math.sqrt( tot_force )/(strength*max_wid);
          if ( tot_force  > 1.0e-3) { 
	     color_indx = (int) (255*ABS(force[2*j])/tot_force);
	     if (color_indx > 255) {System.out.println("color = "+color_indx);}
	     if (color_indx <   0) {System.out.println("color = "+color_indx);}
	     if (force[2*j] >= 0 && force[2*j+1] >= 0) {
	         GL.color(new Color(255 - color_indx, color_indx, 0));
	     } else {
	         GL.color(new Color(255 - color_indx, color_indx, 255));
	     }
    
             // GL.linewidth( wid );
             i1 = endpt1[j];
             i2 = endpt2[j];

	     double tx = x[i1];
	     double ty = y[i1];
	     double hx = x[i2];
	     double hy = y[i2];
	     double dx = hx-tx;
	     double dy = hy-ty;
	     double len = Math.sqrt(dx*dx + dy*dy);
	     dx = wid*dx/len;
	     dy = wid*dy/len;

	     GL.pmv2(tx-dy,ty+dx);
	     GL.pdr2(tx+dy,ty-dx);
	     GL.pdr2(hx+dy,hy-dx);
	     GL.pdr2(hx-dy,hy+dx);
	     GL.pclos();
          } 
       }
    }
    
    /**********************************************************************
    *                     Set Up Display
    **********************************************************************/
    
    double setup_display( 
       int njoints,
       int nmembers, 
       double[] x,
       double[] y,
       double[] len
    )
    {
       int i, j;
       double left, right, down, up;		/* margins */
       double hsize, vsize;			/* window coordinates */
       double min_len;
    
       left  =  BIGM;
       right = -BIGM;
       down  =  BIGM;
       up    = -BIGM;
       for (i=0; i<njoints; i++) {
          if (x[i] < left ) left  = x[i];
          if (x[i] > right) right = x[i];
          if (y[i] < down ) down  = y[i];
          if (y[i] > up   ) up    = y[i];
       }
    
       hsize = vsize = (1+MARGIN)*MAX(right-left, up-down);
       if ( hsize <= 0.0 || vsize <= 0.0 ) {
	  System.err.println("Error in setting window dimensions");
       }
       left  = (left+right-hsize)/2;
       right = left + hsize;
       down  = (up+down-vsize)/2;
       up    = down + vsize;

       GL.ortho2( left, right, down, up );
    
       min_len = BIGM;
       for (j=0; j<nmembers; j++) {
          if (len[j] < min_len) min_len = len[j];
       }
       return 0.10 * min_len;
    }

    /**********************************************************************
    *                     Compute the Square of a double
    **********************************************************************/

    double sq( double x) { return x*x; }

    /**********************************************************************

                Implementation of the 
		Primal Dual (i.e. Self Dual) Simplex Method
		R. Vanderbei, 3 October 1994

    Solves problems in the form:

	     T
	max c x

	A x  = b
	  x >= 0

    A is an m by N matrix (it is convenient to reserve n for 
    the difference N-m).  Artificial variables have been 
    added (hence N > m).  One may assume that the last 
    m columns of A are invertible and hence can be used as 
    a starting basis.

    ***********************************************************************/         
    static final double EPS  = 1.0e-8;
    static final double EPS1 = 1.0e-8;
    static final double EPS2 = 1.0e-10;
    static final double EPS3 = 1.0e-12;
    static final double EPS4 = 1.0e-14;
    static final int MAX_ITER = 1000000;

/**************** start solver() *************************/
void solver(
    int m,		/* number of constraints */
    int n,		/* number of variables */
    int nz,		/* number of nonzeros in sparse constraint matrix */
    int[] ia, 		/* array row indices */
    int[] ka, 		/* array of indices into ia and a */
    double[] a,		/* array of nonzeros in the constraint matrix */
    double[] b, 		/* right-hand side */
    double[] c,          /* objective coefficients */
    double[] x 		/* primal solution (output) */
    )
{
    double [] x_B;	/* primal basics */
    double [] y_N;	/* dual nonbasics */

    double [] dy_N;	/*  dual  basics step direction - values (sparse) */
    int   [] idy_N;	/*  dual  basics step direction - row indices */
    int     ndy_N;	/* number of nonz in dy_N */

    double [] dx_B;	/* primal basics step direction - values (sparse) */
    int   [] idx_B;	/* primal basics step direction - row indices */
    int     ndx_B;	/* number of nonz in dx_B */

    double [] at;	/* sparse data structure for A^T */
    int   [] iat;
    int   [] kat;

    int    [] basics;	/* list of basic variable indices */
    int    [] nonbasics;	/* list of non-basic variable indices */
    int    [] basicflag; /* neg if nonbasic, pos if basic */

    int     col_in;	/* entering column; index in 'nonbasics' */
    int     col_out;	/* leaving column; index in 'basics' */

    int     iter = 0;	/* number of iterations */
    int     i,j,k;
    boolean v=false;

    double  s, t;
    double   primal_obj;

    double [] vec;
    int   [] ivec;
    int     nvec;

    boolean  from_scratch;
		
    /*******************************************************************
    * For convenience, we put...
    *******************************************************************/

    N = n+m;

    /*******************************************************************
    * Negate objective to solve as a max instead of a min
    *******************************************************************/

    for (j=0; j<n; j++) {
	c[j] *= -1;
    }

    /*******************************************************************
    * Add slack variables.  We assume the calling routine allocated
    * enough memory.
    *******************************************************************/

    i = 0;
    k = ka[n];
    for (j=n; j<N; j++) {
	c[j]  = -1000.0;
	a[k] = 1.0;
	ia[k] = i;
	i++;
	k++;
	ka[j+1] = k;
    }
    nz = k;

    /*******************************************************************
    * Read in the Data and initialize the common memory sites.
    *******************************************************************/

    x_B = new double[ m];
    dx_B = new double[ m];
    y_N = new double[ n];
    dy_N = new double[ n];
    vec = new double[ m];
    nonbasics = new int[ n];
    basics = new int[ m];
    basicflag = new int[ N];
    idx_B = new int[ m];
    idy_N = new int[ n];
    ivec = new int[ m];
    at = new double[ nz];
    iat = new int[ nz];
    kat = new int[ m+1];

    /**************************************************************** 
    *  Initialization.              				    *
    ****************************************************************/

    atnum(m,N,ka,ia,a,kat,iat,at);

    for (j=0; j<n; j++) {
	nonbasics[j] = j;
	basicflag[j] = -j-1;
	      y_N[j] = MAX(c[j],1.0);  /* to force dual feasibility */
	      y_N[j] += Math.random();     /* to ensure nondegeneracy   */
    }

    for (i=0; i<m; i++) {
	    basics[i] = n+i;
       basicflag[n+i] = i;
	       x_B[i] = b[i];
    }

    lufac( m, ka, ia, a, basics, false );

    dbsolve( m, x_B ); /* could be done explicitly in terms of bounds/ranges */

    /****************************************************************
    * 	Begin Phase I (i.e., dual simplex method)
    ****************************************************************/

    System.out.println("m = "+m+",n = "+N+",nz = "+nz);

    /****************************************************************
    * 	Main loop                                                   *
    ****************************************************************/

    for (iter=0; iter<MAX_ITER; iter++) {

	Thread thisThread = Thread.currentThread();
	if (animate == thisThread) {
	     try {
		    thisThread.sleep(0);
	     } catch (InterruptedException e) {}
	} else {return;}

        /*************************************************************
        * STEP 6: Print statistics and factor/refactor               *
        *************************************************************/
  
        primal_obj = sdotprod(c,x_B,basics,m);
        // printf("%8d   %14.7e     NA    ", iter, high(primal_obj) );
  
        /*************************************************************
        * STEP 1: Pick most negative basic primal                    *
        *************************************************************/

        col_out = pick_neg(m, x_B);
        if ( col_out == -1 ) break;	/* ready for Phase II */

        /*************************************************************
	*                          -1  T                             *
	* STEP 2: Compute dy  = -(B  N) e                            * 
	*                   N            i			     *
	*         where i = col_out                                  *
        *************************************************************/

	vec[0] = -1.0;
	ivec[0] = col_out;
	nvec = 1;

	nvec = btsolve( m, vec, ivec, nvec );  		

	ndy_N = Nt_times_y( N, at, iat, kat, basicflag, vec, ivec, nvec, 
		     dy_N, idy_N );

        /*************************************************************
	* STEP 3: Ratio test to find entering column                 * 
        *************************************************************/

	col_in = ratio_test( dy_N, idy_N, ndy_N, y_N );

	if (col_in == -1) return; 	/* INFEASIBLE */

        /*************************************************************
	*                        -1                                  *
	* STEP 4: Compute dx  = B  N e                               * 
	*                   B         j                              *
	*                                                            *
        *************************************************************/

	j = nonbasics[col_in];
	for (i=0, k=ka[j]; k<ka[j+1]; i++, k++) {
	     dx_B[i] =  a[k];
	    idx_B[i] = ia[k];
	}
	ndx_B = i;

	ndx_B = bsolve( m, dx_B, idx_B, ndx_B );

        /*************************************************************
        *                                                            *
        * STEP 5: Put       t = x /dx                                *
        *                        i   i                               *
        *                   s = y /dy                                *
        *                        j   j                               *
        *************************************************************/
  
        /* this is inefficient - it should be fixed */
        for (k=0; k<ndx_B; k++) if (idx_B[k] == col_out) break;
  
        t = x_B[col_out]/dx_B[k];
  
        /* this is inefficient - it should be fixed */
        for (k=0; k<ndy_N; k++) if (idy_N[k] == col_in) break;
  
        s = y_N[col_in]/dy_N[k];
  
        /*************************************************************
        * STEP 7: Set y  = y  - s dy                                 *
        *              N    N       N                                *
        *                                                            *
        *             y  = s                                         *
        *              i                                             *
        *                                                            *
        *             x  = x  - t dx                                 *
        *              B    B       B                                *
        *                                                            *
        *             x  = t                                         *
        *              j                                             *
        *************************************************************/
  
        for (k=0; k<ndy_N; k++) {
		j = idy_N[k];
		y_N[j] -= s*dy_N[k];
        }
  
        y_N[col_in] = s;
  
        for (k=0; k<ndx_B; k++) {
		i = idx_B[k];
		x_B[i] -= t*dx_B[k];
        }
  
        x_B[col_out] = t;
  
        /*************************************************************
        * STEP 8: Update basis                                       * 
        *************************************************************/
  
        i =    basics[col_out];
        j = nonbasics[col_in];
        basics[col_out]   = j;
        nonbasics[col_in] = i;
        basicflag[i] = -col_in-1;
        basicflag[j] = col_out;
  
        from_scratch = refactor( m, ka, ia, a, basics, col_out, v );

        /****************************************************************
        * 	Transcribe solution to x vector                             *
        ****************************************************************/
    
        for (j=0; j<N; j++) x[j] = 0.0;
        for (i=0; i<m; i++) x[basics[i]] = x_B[i];

        objval = -dotprod(c,x,n);
        if (from_scratch) {
          System.out.println(
                  Format.floating(8,0,iter)+"   "+
                  Format.floating(14,7,objval)
                  );
        }

        /************************************************
        *   Display Minimum Weight Structure
        ************************************************/

        if (animate_freq.equals("Every Iteration") || iter%m==0) {
          paint_flag = 2;
          paint(g);
        }
    } /* End of Phase I */

    System.out.println("End of Phase I");

    /****************************************************************
    *   Restore objective function by setting                       *
    *                -1  T                                          *
    *         y  = (B  N) c  - c                                    *
    *          N           B    N                                   *
    ****************************************************************/

    nvec = 0;
    for (i=0; i<m; i++) {
	if ( ABS(c[basics[i]]) > EPS ) {
	     vec[nvec] = c[basics[i]];
	    ivec[nvec] = i;
	    nvec++;
	}
    }

    nvec = btsolve( m, vec, ivec, nvec );

    ndy_N = Nt_times_y( N, at, iat, kat, basicflag, vec, ivec, nvec, 
		dy_N, idy_N );  /* use sparse vector dy_N */
					/* temporarily */

    for (j=0; j<n; j++) y_N[j] = -c[nonbasics[j]];
    for (k=0; k<ndy_N; k++) {
	j = idy_N[k];
	y_N[j] += dy_N[k];
    }

    /****************************************************************
    *   Begin Phase II (I.e., primal simplex method)                *
    ****************************************************************/

    for (      ; iter<MAX_ITER; iter++) {

	Thread thisThread = Thread.currentThread();
	if (animate == thisThread) {
	     try {
		    thisThread.sleep(0);
	     } catch (InterruptedException e) {}
	} else {return;}

        /*************************************************************
        * STEP 6: Print statistics and factor/refactor               *
        *************************************************************/
  
        primal_obj = sdotprod(c,x_B,basics,m);
        // printf("%8d   %14.7e     NA    ", iter, high(primal_obj) );
  
        /*************************************************************
        * STEP 1: Pick most negative nonbasic dual                   *
        *************************************************************/

        col_in = pick_neg(n, y_N);
        if ( col_in == -1 ) break;	/* optimal */

        /*************************************************************
	*                        -1                                  *
	* STEP 2: Compute dx  = B  N e                               * 
	*                   B         j                              *
	*         where j = col_in                                   *
        *************************************************************/

	j = nonbasics[col_in];
	for (i=0, k=ka[j]; k<ka[j+1]; i++, k++) {
	     dx_B[i] =  a[k];
	    idx_B[i] = ia[k];
	}
	ndx_B = i;

	ndx_B = bsolve( m, dx_B, idx_B, ndx_B );

        /*************************************************************
	* STEP 3: Ratio test to find leaving column                  * 
        *************************************************************/

	col_out = ratio_test( dx_B, idx_B, ndx_B, x_B );

	if (col_out == -1) return;	/* UNBOUNDED */

        /*************************************************************
	*                          -1  T                             *
	* STEP 4: Compute dy  = -(B  N) e                            * 
	*                   N            i			     *
	*         where i = col_out                                  *
        *************************************************************/

	 vec[0] = -1.0;
	ivec[0] = col_out;
	nvec = 1;

	nvec = btsolve( m, vec, ivec, nvec );  		

	ndy_N = Nt_times_y( N, at, iat, kat, basicflag, vec, ivec, nvec, 
		     dy_N, idy_N );

        /*************************************************************
        * STEP 5: Put       t = x /dx                                *
        *                        i   i                               *
        *                   s = y /dy                                *
        *                        j   j                               *
        *************************************************************/
  
        /* this is inefficient - it should be fixed */
        for (k=0; k<ndx_B; k++) if (idx_B[k] == col_out) break;
  
        t    =    x_B[col_out]/dx_B[k];
  
        /* this is inefficient - it should be fixed */
        for (k=0; k<ndy_N; k++) if (idy_N[k] == col_in) break;
  
        s    =    y_N[col_in]/dy_N[k];
  
        /*************************************************************
        * STEP 7: Set y  = y  - s dy                                 *
        *              N    N       N                                *
        *                                                            *
        *             y  = s                                         *
        *              i                                             *
        *                                                            *
        *             x  = x  - t dx                                 *
        *              B    B       B                                *
        *                                                            *
        *             x  = t                                         *
        *              j                                             *
        *************************************************************/
  
        for (k=0; k<ndy_N; k++) {
		j = idy_N[k];
		y_N[j] -= s*dy_N[k];
        }
  
        y_N[col_in] = s;
  
        for (k=0; k<ndx_B; k++) {
		i = idx_B[k];
		x_B[i] -= t*dx_B[k];
        }
  
        x_B[col_out] = t;
  
        /*************************************************************
        * STEP 8: Update basis                                       * 
        *************************************************************/
  
        i =    basics[col_out];
        j = nonbasics[col_in];
        basics[col_out]   = j;
        nonbasics[col_in] = i;
        basicflag[i] = -col_in-1;
        basicflag[j] = col_out;
  
        from_scratch = refactor( m, ka, ia, a, basics, col_out, v );

        /****************************************************************
        * 	Transcribe solution to x vector                             *
        ****************************************************************/
    
        for (j=0; j<N; j++) x[j] = 0.0;
        for (i=0; i<m; i++) x[basics[i]] = x_B[i];

        objval = -dotprod(c,x,n);
        if (from_scratch) {
          System.out.println(
                  Format.floating(8,0,iter)+"   "+
                  Format.floating(14,7,objval)
                  );
        }

        /************************************************
        *   Display Minimum Weight Structure
        ************************************************/

        if (animate_freq.equals("Every Iteration") || iter%m==0) {
          paint_flag = 2;
          paint(g);
        }
    }   /* End of Phase II */

    paint_flag = 2;
    paint(g);

    primal_obj = sdotprod(c,x_B,basics,m);
    // printf("%8d   %14.7e     NA    \n", iter, primal_obj );
    System.out.println("End of Phase II");

    /****************************************************************
    * 	Free work space                                             *
    ****************************************************************/

    vec = null;
    ivec = null;
    x_B = null;
    y_N = null;
    dx_B = null;
    idx_B = null;
    dy_N = null;
    idy_N = null;
    nonbasics = null;
    basics = null;
    yy = null;
    aa = null;
    tag = null;
    link = null;
    E_d = null;

}   /* End of solver */

int ratio_test(
	double[] dy, 
	int  [] idy,
	int    ndy,
	double[] y
)
{
	int j, jj = -1, k;
	double min = 1.0e+300;

	for (k=0; k<ndy; k++) {
	    if ( dy[k] > EPS1 ) {
	        j = idy[k];
		if ( y[j]/dy[k] < min ) {
			min = y[j]/dy[k];
			 jj = j;
		}
	    }
	}

	return jj;
}

int pick_neg(int m, double[] x)
{
      int i;
      int col = -1;
      double min = -EPS2;

      for (i=0; i<m; i++) {
		if (x[i] < min) { 
			min = x[i];
			col = i;
		}
      }
      return col;
}
/**************** end solver() *************************/

    static double[] aa=null;
    static double[] yy=null;
    static int[] tag=null;
    static int  currtag=1;
    static int[] link=null;
    static int N;

    int Nt_times_y( 
        int n, 
        double[] at, 
        int[] iat, 
        int[] kat, 
        int[] basicflag,
        double[] y, 
        int[] iy, 
        int ny, 
        double[] yN,
        int[] iyN
    )
    {
      int i,j,jj,k,kk;

      if ( aa  == null) {aa = new double[N]; for (j=0; j<N; j++) aa[j] = 0;}
      if ( tag == null) { tag= new int[N]; for (j=0; j<N; j++) tag[j] = 0; }
      if (link == null) {link= new int[N+2]; for (j=0; j<N+2; j++) link[j] = 0;}

      jj = -1;
      for (k=0; k<ny; k++) {
	i = iy[k];
	for (kk=kat[i]; kk<kat[i+1]; kk++) {
	    j = iat[kk];
	    if (basicflag[j] < 0) {
		if (tag[j] != currtag) {
		    aa[j] = 0.0;
		    tag[j] = currtag;
		    link[jj+1] = j+1;
		    jj = j;
		}
		aa[j] += y[k]*at[kk];
	    }
	}
      }
      link[jj+1] = n+1;
      currtag++;

      k = 0;
      for (jj=link[0]; jj<=n; jj=link[jj]) {
	if ( ABS(aa[jj-1]) > EPS1 ) {
             yN[k] = aa[jj-1];
            iyN[k] = -basicflag[jj-1]-1;
            k++;
	}
      }
      return k;
    }

    double sdotprod(double[] c, double[] x_B, int[] basics, int m)
    {
	int i;
	double prod = 0.0;

	for (i=0; i<m; i++) { prod += c[basics[i]]*x_B[i]; }

	return prod;
    }
/*####### lueta.c ################################*/
    static final int E_N = 200;
    static final int E_NZ = 20000;
    static final int LARGE = 100000;

    static final double  EPSNUM=1.0e-9;
    static final int  MD =1;

    static int[]    E_d=null;  /* Eta file; new column location */
    static double[] E=null;    /* Eta file - values (sparse matrix) */
    static int[]   iE=null;    /* Eta file - row indices */
    static int[]   kE=null;    /* Eta file - column start positions */
    static int     e_iter = 0; /* num of iters since last refactorization */
    static int     enz=0;


    static  int     rank;
    static  int[]   kL =null, iL =null, 
		    kLt=null, iLt=null,
		    kU =null, iU =null,
		    kUt=null, iUt=null;
    static  int[]   colperm=null, icolperm=null, rowperm=null, irowperm=null;
    static  double[] L=null, Lt=null, U=null, Ut=null, diagU=null;

    /*-----------------------------------------------------------------+
    | LU factorization.                                                |
    | Input:                                                           |
    |    m          number of rows (= number of columns)               |
    |    kA, iA, A  three array sparse representation of m by n        |
    |               matrix A                                           |
    |    basis      array of m out of n of the column indices of A     |
    |               specify a submatrix B of A                         |
    | Output:                                                          |
    |    static global variables (only visible to other routines in    |
    |    this file:                                                    |
    |                                                                  |
    |    rank       rank of B                                          |
    |    kL, iL, L, three array sparse representation of L             |
    |    kUt,iUt,Ut three array sparse representation of U transpose   |
    |               without its diagonal                               |
    |    diagU      diagonal entries of U                              |
    |    colperm, icolperm, rowperm, irowperm                          |
    |               column and row permutations and their inverses    */
    
    boolean refactor(
        int m,
        int[] kA,
        int[] iA,
        double[] A,
        int[] basics,
        int col_out,
        boolean v
    )
    {
	double rffactor = 1.0;
	boolean    from_scratch;
	int    k;

        /*------------------------------------------------------+
        | Check if it is time to refactor from scratch         */

	if (e_iter > 0) {
	    from_scratch = true;
	    for (k=kE[e_iter]; k<kE[e_iter+1]; k++) {
	        if (iE[k] == col_out) {
		    from_scratch = false;
		    break;
	        }
	    }
	} else {
	    from_scratch = false;
	}
	if ( e_iter >= E_N-1 || from_scratch == true) {
		lufac( m, kA, iA, A, basics, v );
		enz = 0;
		e_iter = 0;
		from_scratch = true;
		return from_scratch;
	}

	E_d[e_iter] = col_out;
	e_iter++;

	from_scratch = false;
	return from_scratch;
    }

    void lufac( int m, int[] kA, int[] iA, double[] A, int[] basis, boolean v )
    {
        int     kk, kkk, tag, rowdeg, coldeg, row=0, col, row2, col2;

        int     i, j, k, cnt, lnz, unz, lnzbnd, unzbnd, okey, deg,
                heapnum, cur, method=MD;

        int[]   degB=null, degBt=null, hkey=null, 
		heap=null, iheap=null, iwork=null, iwork2=null;

        VALIND  tempB;
	VALIND[][] B=null, Bt=null;

        double  narth;

        /*---------------------------------------------------------+
        | allocate space for perm and iperm.                      */

	colperm = new int[m];
	icolperm = new int[m];
	rowperm = new int[m];
	irowperm = new int[m];

        /*---------------------------------------------------------+
        | allocate space for work arrays.                         */

	degB = new int[m];
	degBt = new int[m];
	hkey = new int[m];
	heap = new int[m+1];
	iheap = new int[m];
	iwork = new int[m];
	iwork2 = new int[m];

        /*---------------------------------------------------------+
        | calculate degrees in B and Bt                           */

        for (i=0; i<m; i++) { degBt[i] = 0; }
        for (i=0; i<m; i++) {
                degB[i] = kA[ basis[i]+1 ] - kA[ basis[i] ];
                for (k=kA[ basis[i] ]; k<kA[ basis[i]+1 ]; k++) {
                        degBt[ iA[k] ]++;
                }
        }

        /*---------------------------------------------------------+
        | calculate initial estimate of number of nonzeros in      |
        | L and Ut                                                */

        lnzbnd = 0;
        for (i=0; i<m; i++) lnzbnd += degB[i];
        lnzbnd = lnzbnd/2;
        unzbnd   = lnzbnd;

        /*---------------------------------------------------------+
        | allocate enough space to store L and Ut                  |
        | (without any fillin)                                    */

	kL    = new int[m+1];
	iL    = new int[lnzbnd];
	L     = new double[lnzbnd];
	kUt   = new int[m+1];
	iUt   = new int[unzbnd];
	Ut    = new double[unzbnd];
	diagU = new double[m];

        B = new VALIND[m][];
        Bt = new VALIND[m][];
        for (i=0; i<m; i++) {
	    B[i] = new VALIND[degB[i]];
	    Bt[i] = new VALIND[degBt[i]];
	    for (k=0; k<degB[i]; k++) B[i][k] = new VALIND();
	    for (k=0; k<degBt[i]; k++) Bt[i][k] = new VALIND();
        }

        /*---------------------------------------------------------+
        | initialize B and Bt                                     */

        for (i=0; i<m; i++) { iwork[i] = 0; }
        for (j=0; j<m; j++) {
            kkk = 0;
            for (k=kA[ basis[j] ]; k<kA[ basis[j]+1 ]; k++) {
                row = iA[k];
                kk  = iwork[row];
                B[j][kkk].i = row;
                B[j][kkk].d = A[k];
                Bt[row][kk].i = j;
                Bt[row][kk].d = A[k];
                iwork[row]++;
                kkk++;
            }
        }

        /*---------------------------------------------------------+
        | miscellaneous initializations.                          */

        for (i=0; i<m; i++) { 
            icolperm[i] = -1;
            irowperm[i] = -1;
            iwork[i] = 0; 
            iwork2[i] = -1; 
        }

        rank = m; tag = 0; lnz = 0; unz = 0; kL[0] = 0; kUt[0] = 0;

        /*---------------------------------------------------------+
        | hkey encodes the tie-breaking rule - currently the rule  |
        | is somewhat random.  to make it first occuring minimum,  |
        | change the formula to:                                   |
        |       hkey[node] = degree[node]*m + node;                |
        | warning: with this definition of hkey, there is the      |
        | possibility of integer overflow on moderately large      |
        | problems.                                                |
        |                                                         */

        for (j=0; j<m; j++) {
            if (method == MD) hkey[j] = degB[j];
            else              hkey[j] = j;

            if (hkey[j]==0) hkey[j]=m+1;
        }

        /*---------------------------------------------------------+
        | set up heap structure for quickly accessing minimum.    */

        heapnum = m;
        for (j=m-1; j>=0; j--) {
                cur = j+1;
                iheap[j] = cur;
                heap[cur] = j;
                hfall( heapnum, hkey, iheap, heap, cur );
        }

        /*---------------------------------------------------------+
        | the min degree ordering loop                            */

        for (i=0; i<m; i++) {

                /*------------------------------------------------+
                |  select column with min column degree          */

                col    = heap[1];
                coldeg = degB[col];

                if (coldeg == 0) {
                    System.out.println(
			"singular matrix. rank deficiency = "+(m-i)
			);
                    rank = i;
		    break;
                } 

                /*------------------------------------------------+
                |  select pivot element from this column by       |
                |  choosing nonzero whose row is of minimal       |
                |  degree                                        */

                rowdeg = m+1;
                for (k=0; k<coldeg; k++) {
                    if ( degBt[ B[col][k].i ] < rowdeg 
                         && ABS( B[col][k].d ) > EPSNUM ) {
                        row    = B[col][k].i;
                        rowdeg = degBt[row];
                    }
                }
                if (rowdeg == m+1) {
                    hkey[col]=m+2;
                    hfall( heapnum, hkey, iheap, heap, iheap[col] ); 
                    if (hkey[heap[1]] == m+2) {
                        System.out.println(
			    "singular matrix. rank deficiency = "+(m-i)
			    );
                        rank = i;
                        break;
                    } else {
			continue;
                    }
                }

                /*------------------------------------------------+
                |  update permutation information                */

                colperm[i] = col;
                icolperm[col] = i;

                rowperm[i] = row;
                irowperm[row] = i;

                /*------------------------------------------------+
                |  reallocate space for L, iL, Ut, and iUt as     |
                |        necessary.                               |
                |                                                 |
                |  lnz stores the number of nonzeros in L so far  |
                |  lnzbnd is an estimate of how many will be in L |
                |  unz stores the number of nonzeros in U so far  |
                |  unzbnd is an estimate of how many will be in U*/

                cnt = lnz + coldeg-1 + coldeg*rowdeg/2;
                if (cnt > lnzbnd) {
		    L  = (double[] ) Memory.alloc(L, cnt);
		    iL = (int[] )    Memory.alloc(iL, cnt);
		    lnzbnd = cnt;
                }

                cnt = unz + rowdeg-1 + coldeg*rowdeg/2;
                if (cnt > unzbnd) {
		    Ut  = (double[] ) Memory.alloc(Ut, cnt);
		    iUt = (int[] )    Memory.alloc(iUt, cnt);
		    unzbnd = cnt;
                }

                /*------------------------------------------------+
                |  copy pivot column into L and pivot row into    |
                |  Ut.                                           */

                kL[i+1] = kL[i] + coldeg-1;

                for (k=0; k<coldeg; k++) {
                    if ( B[col][k].i != row ) {
                        iL[lnz] = B[col][k].i;
                         L[lnz] = B[col][k].d;
                           lnz++;
                    }
                }

                kUt[i+1] = kUt[i] + rowdeg-1;

                for (k=0; k<rowdeg; k++) {
                    if ( Bt[row][k].i != col ) {
                        iUt[unz] = Bt[row][k].i;
                         Ut[unz] = Bt[row][k].d;
                            unz++;
                    } else {
                        diagU[i] = Bt[row][k].d;
                    }
                }

                /*------------------------------------------------+
                |  remove eliminated elements from B and Bt      */

                for (k=0; k<coldeg; k++) {
                    row2 = B[col][k].i;
                    degBt[row2]--;
                    for (kk=0; Bt[row2][kk].i != col; kk++) ;

                    tempB = Bt[row2][ degBt[row2] ];
                    Bt[row2][ degBt[row2] ] = Bt[row2][kk];
                    Bt[row2][kk] = tempB;
                }

                for (k=0; k<rowdeg; k++) {
                    col2 = Bt[row][k].i;
                    degB[col2]--;
                    for (kk=0; B[col2][kk].i != row; kk++) ;

                    tempB = B[col2][ degB[col2] ];
                    B[col2][ degB[col2] ] = B[col2][kk];
                    B[col2][kk] = tempB;
                }
                degB[col] = 0;
                degBt[row] = 0;

                /*------------------------------------------------+
                |  update heap                                   */

                okey = hkey[col];
                heap[1] = heap[heapnum];
                iheap[heap[1]] = 1;
                heapnum--;
                if (okey < hkey[heap[1]]) 
                        hfall(heapnum, hkey, iheap, heap, 1);

                /*------------------------------------------------+
                |  generate fillin and update elements           */

                for (k=kL[i]; k<kL[i+1]; k++) {
                    row2 = iL[k];
                    tag++;
                    for (kk=0; kk<degBt[row2]; kk++) {
                        iwork[ Bt[row2][kk].i] = tag; /* tag these columns */
                        iwork2[Bt[row2][kk].i] = kk;  /* say where they are */
                    }
                    for (kk=kUt[i]; kk<kUt[i+1]; kk++) {
                        col2 = iUt[kk];
                        if ( iwork[col2] == tag ) {
                            Bt[row2][iwork2[col2]].d -= L[k]*Ut[kk]/diagU[i];
                        } else {
                            deg = degBt[row2];
			    Bt[row2] = (VALIND[])Memory.alloc(Bt[row2],deg+1);
			    Bt[row2][deg] = new VALIND();
                            Bt[row2][deg].i = col2;
                            Bt[row2][deg].d = -L[k]*Ut[kk]/diagU[i];
                            degBt[row2]++;
                        }
                    }
                }

                for (k=kUt[i]; k<kUt[i+1]; k++) {
                    col2 = iUt[k];
                    tag++;
                    for (kk=0; kk<degB[col2]; kk++) {
                        iwork[ B[col2][kk].i] = tag; /* tag these rows */
                        iwork2[B[col2][kk].i] = kk;  /* say where they are */
                    }
                    for (kk=kL[i]; kk<kL[i+1]; kk++) {
                        row2 = iL[kk];
                        if ( iwork[row2] == tag ) {
                            B[col2][iwork2[row2]].d -= L[kk]*Ut[k]/diagU[i];
                        } else {
                            deg = degB[col2];
			    B[col2] = (VALIND[])Memory.alloc(B[col2],deg+1);
			    B[col2][deg] = new VALIND();
                            B[col2][deg].i = row2;
                            B[col2][deg].d = -L[kk]*Ut[k]/diagU[i];
                            degB[col2]++;
                        }
                    }
                }

                /*------------------------------------------------+
                |  adjust heap                                   */

                for (k=kUt[i]; k<kUt[i+1]; k++) {
                        col2 = iUt[k];
                        if (method == MD) {
                                hkey[col2] = degB[col2];
                        } else {
                                hkey[col2] = col2;
                        }
                        if (hkey[col2]==0) hkey[col2]=m+1;
                        hrise( hkey, iheap, heap, iheap[col2] );
                        hfall( heapnum, hkey, iheap, heap, iheap[col2] ); 
                }
        }
    end:
        /*------------------------------------------------+
        |  process dependent rows/cols                   */

        i = rank;
        for (col=0; col<m; col++) {
            if (icolperm[col] == -1) {
                colperm[i] = col;
                icolperm[col] = i;
                i++;
            }
        }

        i = rank;
        for (row=0; row<m; row++) {
            if (irowperm[row] == -1) {
                rowperm[i] = row;
                irowperm[row] = i;
                i++;
            }
        }

        for (i=rank; i<m; i++) {
                kL[i+1] = kL[i];
                kUt[i+1] = kUt[i];
                diagU[i] = 0.0;
        }

        /*------------------------------------------------+
        |  free up space                                 */

	for (i=0; i<m; i++) { B[i] = Bt[i] = null; }
	degB = null;
	degBt = null;
	hkey = null;
	heap = null;
	iheap = null;
	iwork = null;
	iwork2 = null;
	B = null;
	Bt = null;

        /*------------------------------------------------+
        |  update "i" arrays to new indices              */

        for (k=0; k<kL[m]; k++) iL[k] = irowperm[iL[k]];
        for (k=0; k<kUt[m]; k++) iUt[k] = icolperm[iUt[k]];

        /*------------------------------------------------+
        |  divide each column of L by diagonal           */

        for (i=0; i<m; i++) {
            for (k=kL[i]; k<kL[i+1]; k++) {
                L[k] /= diagU[i];
            }
        }

        /*---------------------------------------------------------+
        | calculate and print statistics.                         */

        narth = 0.0e0;
        for (i=0; i<m; i++) {
                k = kL[i+1]-kL[i];   narth += (double) k*k;
                k = kUt[i+1]-kUt[i]; narth += (double) k*k;
        }
        narth = narth + 3*kL[m] + 3*kUt[m] + 2*m;

        lnz    = kL[m];
        unz    = kUt[m];
        if (v) {
                System.out.println(""+Format.floating(9,0,lnz)+"   "+
				      Format.floating(9,0,unz)+" "+
				      Format.floating(15,0,narth));
        }

	Lt = new double[ lnz];
	iLt = new int[ lnz];
	kLt = new int[ m+1];

	U = new double[  unz];
	iU = new int[  unz];
	kU = new int[  m+1];

	atnum(m,m,kL, iL, L, kLt,iLt,Lt);
	atnum(m,m,kUt,iUt,Ut,kU, iU, U );

	if ( E_d == null ) {
	    E_d = new int[ E_N];

	    E = new double[ E_NZ];
	    iE = new int[ E_NZ];
	    kE = new int[ E_N+1];
	}
	kE[0] = 0;
    }

    /*-----------------------------------------------------------------+
    | Forward/backward solve using LU factorization                    |
    | Input:                                                           |
    |    m          dimension of array y                               |
    |    y          array containing right-hand side                   |
    |                                                                  |
    |    static global variables (assumed setup by lufac()):           |
    |                                                                  |
    |    rank       rank of B                                          |
    |    kL, iL, L, three array sparse representation of L             |
    |    kUt,iUt,Ut three array sparse representation of U transpose   |
    |               without its diagonal                               |
    |    diagU      diagonal entries of U                              |
    |    colperm, icolperm, rowperm, irowperm                          |
    |               column and row permutations and their inverses     |
    | Output:                                                          |
    |                                          -1                      |
    |    y          array containing solution B  y                     |
    |                                                                  |
    |    integer flag indicating whether system is consistent         */

    void     dbsolve(int m, double[] y)
    {
        int i;
        int k, row;
        double beta;
	double[] dwork;
        double eps;

        dwork = new double[m];

        if (rank < m) eps = EPSSOL * maxv(y,m);
        for (i=0; i<m; i++) dwork[i] = y[i];
        for (i=0; i<m; i++) y[irowperm[i]] = dwork[i];

        /*------------------------------------------------------+
        |               -1                                      |
        |       y  <-  L  y                                    */

        for (i=0; i<rank; i++) {
                beta = y[i];
                for (k=kL[i]; k<kL[i+1]; k++) {
                        row = iL[k];
                        y[row] -= L[k]*beta;
                }
        }

        /*------------------------------------------------------+
        |               -1                                      |
        |       y  <-  U  y                                    */

        for (i=m-1; i>=rank; i--) {
                y[i] = 0.0;
        }
        for (i=rank-1; i>=0; i--) {
                beta = y[i];
                for (k=kUt[i]; k<kUt[i+1]; k++) {
                        beta -= Ut[k]*y[iUt[k]];
                }
                y[i] = beta/diagU[i];
        }

        for (i=0; i<m; i++) dwork[i] = y[i];
        for (i=0; i<m; i++) y[colperm[i]] = dwork[i];

        dwork = null;
    }
    /*-----------------------------------------------------------------+
    | Forward/backward solve using LU factorization                    |
    | Input:                                                           |
    |    m          dimension of array y                               |
    |    y          array containing right-hand side                   |
    |                                                                  |
    |    static global variables (assumed setup by lufac()):           |
    |                                                                  |
    |    rank       rank of B                                          |
    |    kL, iL, L, three array sparse representation of L             |
    |    kUt,iUt,Ut three array sparse representation of U transpose   |
    |               without its diagonal                               |
    |    diagU      diagonal entries of U                              |
    |    colperm, icolperm, rowperm, irowperm                          |
    |               column and row permutations and their inverses     |
    | Output:                                                          |
    |                                          -1                      |
    |    y          array containing solution B  y                     |
    |                                                                  |
    |    integer flag indicating whether system is consistent         */

    int  bsolve(
	int m, 
	double[] sy,
	int[] iy,
	int ny
    )
    {
        int i,j;
        int k, row;
        double beta;
        double eps;

	if (  yy  == null) {yy = new double[m]; for (i=0; i<m; i++)yy[i] = 0; }
        if ( tag == null) { tag = new int[N]; for (j=0; j<N; j++) tag[j] = 0; }

	for (k=0; k<ny; k++) {
	    i = irowperm[iy[k]];
	    yy[i] = sy[k];
	    tag[i] = currtag;
	    addtree(i);
	}

        if (rank < m) eps = EPSSOL * maxv(sy,ny);

        /*------------------------------------------------------+
        |               -1                                      |
        |       y  <-  L  y                                    */

        for (i=getfirst(); i < rank && i != -1; i=getnext()) {
                beta = yy[i];
                for (k=kL[i]; k<kL[i+1]; k++) {
                        row = iL[k];
			if (tag[row] != currtag) {
			    yy[row] = 0.0;
			    tag[row] = currtag;
			    addtree(row);
			}
                        yy[row] -= L[k]*beta;
                }
        }

        /*------------------------------------------------------+
        |               -1                                      |
        |       y  <-  U  y                                    */

        for (i=getlast(); i >= rank && i != -1; i=getprev()) {
                yy[i] = 0.0;
        }
        for ( ; i>=0; i=getprev()) {
                beta = yy[i]/diagU[i];
                for (k=kU[i]; k<kU[i+1]; k++) {
			row = iU[k];
			if (tag[row] != currtag) {
			    yy[row] = 0.0;
			    tag[row] = currtag;
			    addtree(row);
			}
			yy[row] -= U[k]*beta;
                }
                yy[i] = beta;
        }

	ny = 0;
	for (i=getfirst(); i != -1; i=getnext()) {
	    if ( ABS(yy[i]) > EPS4 ) {
	        sy[ny] = yy[i];
	        iy[ny] = colperm[i];
	        ny++;
	    }
	}

	currtag++;
	killtree();

	ny = Gauss_Eta( m, sy, iy, ny);

	/*************************************************************
	* Update E and save col_out in E_d[e_iter]                   *
	*************************************************************/

	E  = (double[] ) Memory.alloc(E, (int)MAX(E_NZ, enz+ny));
	iE = (int[] )    Memory.alloc(iE, (int)MAX(E_NZ, enz+ny));

	for (i=0, k=kE[e_iter]; i<ny; i++, k++) {
	   E[k] = sy[i];
	  iE[k] = iy[i];
	}
	enz = k;
	kE[e_iter+1] = enz;

        return ny;
    }

    /*-----------------------------------------------------------------+
    | Forward/backward solve using LU factorization                    |
    | Input:                                                           |
    |    m          dimension of array y                               |
    |    y          array containing right-hand side                   |
    |                                                                  |
    |    static global variables (assumed setup by lufac()):           |
    |                                                                  |
    |    rank       rank of B                                          |
    |    kL, iL, L, three array sparse representation of L             |
    |    kUt,iUt,Ut three array sparse representation of U transpose   |
    |               without its diagonal                               |
    |    diagU      diagonal entries of U                              |
    |    colperm, icolperm, rowperm, irowperm                          |
    |               column and row permutations and their inverses     |
    | Output:                                                          |
    |                                          -T                      |
    |    y          array containing solution B  y                     |
    |                                                                  |
    |    integer flag indicating whether system is consistent         */

    int     btsolve(
        int m,
        double[] sy,
        int[] iy,
        int ny
    )
    {
        int i,j;
        int k, row;
        double beta;
        double eps;

	if (  yy  == null) {yy = new double[m]; for (i=0; i<m; i++)yy[i] = 0; }
        if ( tag == null) { tag = new int[N]; for (j=0; j<N; j++) tag[j] = 0; }

	ny = Gauss_Eta_T ( m, sy, iy, ny );

        for (k=0; k<ny; k++) {
	    i = icolperm[iy[k]];
            yy[i] = sy[k];
	    tag[i] = currtag;
	    addtree(i);
        }

        if (rank < m) eps = EPSSOL * maxv(sy,ny);

        /*------------------------------------------------------+
        |               -T                                      |
        |       y  <-  U  y                                    */

        for (i=getfirst(); i < rank && i != -1; i=getnext()) {
                beta = yy[i]/diagU[i];
                for (k=kUt[i]; k<kUt[i+1]; k++) {
                        row = iUt[k];
			if (tag[row] != currtag) {
			    yy[row] = 0.0;
			    tag[row] = currtag;
			    addtree(row);
			}
                        yy[row] -= Ut[k]*beta;
                }
                yy[i] = beta;
        }
        for (i=getlast(); i >= rank && i != -1; i=getprev()) {
                yy[i] = 0.0;
        }

        /*------------------------------------------------------+
        |               -T                                      |
        |       y  <-  L  y                                    */

        for ( ; i>=0; i=getprev()) {
                beta = yy[i];
                for (k=kLt[i]; k<kLt[i+1]; k++) {
		    row = iLt[k];
		    if (tag[row] != currtag) {
			yy[row] = 0.0;
			tag[row] = currtag;
			addtree(row);
		    }
		    yy[row] -= Lt[k]*beta;
                }
        }

	ny = 0;
	for (i=getfirst(); i != -1; i=getnext()) {
	    if ( ABS(yy[i]) > EPS4 ) {
	        sy[ny] = yy[i];
	        iy[ny] = rowperm[i];
	        ny++;
	    }
	}

	currtag++;
	killtree();

        return ny;
    }
    /*############## HERE I AM */

    /*****************************************************************
    *  Gaussian elimination for Eta transformations which will solve *
    * each system E ... E  d = a for d.				 *
    *              1     s                                           *
    *****************************************************************/

    int Gauss_Eta( 
        int m, 
        double[] dx_B, 
        int[] idx_B, 
        int   ndx_B 
    )
    {
      int i, j, k, col, kcol=0, ii;
      double temp;

      if ( aa  == null) {aa = new double[N]; for (j=0; j<N; j++) aa[j] = 0;}
      if ( tag == null) { tag= new int[N]; for (j=0; j<N; j++) tag[j] = 0; }
      if (link == null) {link= new int[N+2]; for (j=0; j<N+2; j++) link[j] = 0;}

      if (e_iter <= 0) return ndx_B;

      ii = -1;
      for (k=0; k<ndx_B; k++) {
	i = idx_B[k];
	aa[i] = dx_B[k];
	tag[i] = currtag;
	link[ii+1] = i+1;
	ii = i;
      }
      for (j=0; j<e_iter; j++) {
	col = E_d[j];

	for (k=kE[j]; k<kE[j+1]; k++) {
	    i = iE[k];
	    if (tag[i] != currtag) {
		aa[i] = 0.0;
		tag[i] = currtag;
	        link[ii+1] = i+1;
	        ii = i;
	    }
	    if (i == col) kcol = k;
	}
    
	temp = aa[col]/E[kcol];
	if (temp != 0.0) {
	    for (k=kE[j]; k<kcol; k++) {
	        i = iE[k];
	        aa[i] -= E[k] * temp;
	    }
            aa[col] = temp;
            for (k=kcol+1; k<kE[j+1]; k++) {
	        i = iE[k];
	        aa[i] -= E[k] * temp;	
	    }
	}
      }
      link[ii+1] = m+1;
      currtag++;

      k = 0;
      for (i=link[0]; i<=m; i=link[i]) {
	if ( ABS(aa[i-1]) > EPS4 ) {
	     dx_B[k] = aa[i-1];
	    idx_B[k] = i-1;
	    k++;
	}
      }
      ndx_B = k;

      return ndx_B;
    }


    /*****************************************************************
    *  Gaussian elimination for Eta transformations which will solve *
    * each system B y = c for y                             	 *
    *****************************************************************/

    static int Gauss_Eta_T( 
      int m, 
      double[] vec, 
      int[] ivec, 
      int nvec 
    )
    {
      int i, j, k, kk=0, kkk=0, col;
      double temp;

      if ( aa  == null) {aa = new double[N]; for (j=0; j<N; j++) aa[j] = 0;}
      if ( tag == null) { tag= new int[N]; for (j=0; j<N; j++) tag[j] = 0; }

      for (j=e_iter-1; j>=0; j--) {
	col = E_d[j];

        for (k=0; k<nvec; k++) {
	    i = ivec[k];
	    if (i == col) kk = k;
	    aa[i] = vec[k];
	    tag[i] = currtag;
	}

	if (tag[col] != currtag) {
	    vec[nvec] = 0.0;
	    ivec[nvec] = col;
	    kk = nvec;
	    nvec++;
	    aa[col] = 0.0;
	    tag[col] = currtag;
	}
	temp = vec[kk];
	for (k=kE[j]; k<kE[j+1]; k++) {
	    i = iE[k];
	    if (i == col) kkk = k;
	    if (tag[i] == currtag) {
	        if (i != col) {
		    temp -= E[k]*aa[i];
		}
	    }
	}
        currtag++;

	vec[kk] = temp/E[kkk];
      }
      return nvec;
    }
/*########### tree.c #############################*/
class TNODE {
    int   data;
    TNODE parent;
    TNODE left;
    TNODE right;
} 

static TNODE root=null;

static void killnode( TNODE node )
{
    if (node.left  != null) killnode(node.left);;
    if (node.right != null) killnode(node.right);;
    if (node != null) node = null;
}

void killtree( )
{
    if (root != null) killnode(root);
    root = null;
}

void addtree( int data )
{
    TNODE  node = root;
    TNODE  parent=null;

    if (root == null) {
	root = new TNODE();
	root.data   = data;
	root.parent = null;
	root.left   = null;
	root.right  = null;
	return;
    }
    while ( node != null ) {
	     if ( node.data > data ) { parent = node; node = node.left; }
	else if ( node.data < data ) { parent = node; node = node.right; }
	else                          { return; }	/* already there */
    }

    node = new TNODE();
    node.data   = data;
    node.parent = parent;
    node.left   = null;
    node.right  = null;
    if (parent.data > data) { parent.left  = node; }
    else                     { parent.right = node; }
}

void deltree( int data )
{
    TNODE  node   = root;
    TNODE  parent = null;
    TNODE  node1,  node2;

    while ( node != null && node.data != data ) {
	     if ( node.data > data ) { node = node.left; }
	else if ( node.data < data ) { node = node.right; }
    }

    if (node == null) { return; }  /* not there anyway */

    parent = node.parent;

    if (node.right == null) {
	node1 = node.left;
	if (node1 != null) { node1.parent = parent; }
    } else if (node.left == null) {
	node1 = node.right;
	node1.parent = parent;
    } else {
	node1 = node.left;
        for ( node2 = node1; node2.right != null; node2 = node2.right ) { }
        node2.right = node.right;
	node.right.parent = node2;
    
        node.left.parent = parent;
    }
    if (parent == null) {
	root = node1;
    } else {
        if (parent.data > data) { parent.left  = node1; }
	                    else { parent.right = node1; }
    }

    node = null;
}

static TNODE  curnode=null;

int getfirst( )
{
    TNODE  node;
    TNODE  parent=null;

    if (root == null) { /* printf("getfirst: empty tree \n"); */ return -1; }

    for (node=root; node!=null; parent=node, node=node.left) { }

    curnode=parent;

    return curnode.data;
}

int getnext( )
{
    TNODE  node;
    TNODE  par=null;

    if (curnode==null) { /*printf("getnext: no current node \n");*/ return -1; }

    if (curnode.right!=null) {
        for (node=curnode.right; node!=null; par=node, node=node.left) { }
	curnode = par;
	return curnode.data;
    }
    for (node=curnode.parent; node!=null; node=node.parent) {
	 if ( node.data > curnode.data ) break;
    }
    curnode = node;
    if (curnode!=null) {
	return curnode.data;
    } else {
	return -1;		/* no more */
    }
}

int getlast( )
{
    TNODE  node;
    TNODE  parent = null;

    if (root == null) { /* printf("getlast: empty tree \n"); */ return -1; }

    for (node=root; node!=null; parent=node, node=node.right) { }

    curnode=parent;

    return curnode.data;
}

int getprev( )
{
    TNODE  node;
    TNODE  par = null;

    if (curnode==null) { /*printf("getnext: no current node \n");*/ return -1; }

    if (curnode.left!=null) {
        for (node=curnode.left; node!=null; par=node, node=node.right) { }
	curnode = par;
	return curnode.data;
    }
    for (node=curnode.parent; node!=null; node=node.parent) {
	 if ( node.data < curnode.data ) break;
    }
    curnode = node;
    if (curnode!=null) {
	return curnode.data;
    } else {
	return -1;		/* no more */
    }
}

static void printnode( TNODE  node )
{
    int parent, left, right;

    if (node != null) {
        if (node.parent!=null) {parent=node.parent.data;} else {parent = -1;}
        if (node.left  !=null) {left  =node.left  .data;} else {left   = -1;}
        if (node.right !=null) {right =node.right .data;} else {right  = -1;}
	printnode( node.left );
	System.out.println("    "+
	    Format.floating(4,0,node.data)+" "+
	    Format.floating(4,0,parent)+" "+
	    Format.floating(4,0,left)+" "+
	    Format.floating(4,0,right)
	    );
	printnode( node.right );
    }
}

void printtree( )
{
    if (root != null) System.out.println("root node is "+
			  Format.floating(4,0,root.data));
    System.out.println("  data parent left right");
    printnode( root );
}

/************************************************************************
	   TEST PROGRAM

#define N 50

main()
{
    int data, outdata;
    int list[N], list2[N];
    int i,j,k;

    for (k=0; k<5; k++) {
        for (i=0; i<N; i++) {
	    list[i]  = 0;
	    list2[i] = 0;
        }

        for (i=0; i<3; i++) {
	    data = N*drand48();
	    printf("          %4d \n", data);
	    list[data] = 1;
	    addtree( data );
        }

        for (outdata = getfirst(); ; outdata=getnext()) {
	    list2[outdata] = 1;
            printf("%4d \n", outdata);
	    if (outdata >= N-1) break;
            for (i=0; i<3; i++) {
	        data = outdata + 1 + (N-outdata-1)*drand48();
	        printf("          %4d \n", data);
	        list[data] = 1;
	        addtree( data );
            }
        }

	printtree();

        killtree();

        for (i=0; i<N; i++) {
	    printf(" %4d %4d %4d ", i, list[i], list2[i]);
	    if (list[i] == list2[i]) { printf("\n"); }
	    else                     { printf(" * \n"); }
        }
    }
}
***********************************************************************/
/*################################################*/

    double dotprod(               /* inner product between n-vectors x and y */
	double[] x,
	double[] y,
	int n
    )	     
    {
	int i; 
	double dotprod=0.0e0;

	for (i=0; i<n; i++) dotprod += x[i]*y[i];

	return (dotprod);
    }

    void smx(                     /* y = sparse matrix (a,ka,ia) times x */
	int m,
	int n,
	double[] a,
	int[] ka,
	int[] ia,
	double[] x,
	double[] y
    )    
    {
	int i,j,k;

	for (i=0; i<m; i++) y[i] = 0.0e0;
	for (j=0; j<n; j++) 
		for (k=ka[j]; k<ka[j+1]; k++)
			y[ia[k]] += a[k]*x[j];
    }

    void atnum(                   /* (kat,iat,at) = transpose of (ka,ia,a) */
	int m,
	int n,
	int[] ka,
	int[] ia,
	double[] a,      
	int[] kat,
	int[] iat,
	double[] at
    )  
    {
        int i,j,k,row,addr;
	int[] iwork;

	iwork = new int[m];
	for (i=0; i<m; i++) {iwork[i] = 0;}

	for (k=0; k<ka[n]; k++) {
		row = ia[k];
		iwork[row]++;
	}
	kat[0] = 0;
	for (i=0; i<m; i++) {
		kat[i+1] = kat[i] + iwork[i];
		iwork[i] = 0;
	}
	for (j=0; j<n; j++) {
		for (k=ka[j]; k<ka[j+1]; k++) {
			row = ia[k];
			addr = kat[row] +iwork[row];
			iwork[row]++;
			iat[addr] = j;
			at[addr]  = a[k];
		}
	}
    }


    /*  *** qksort: sort v[left]...v[right] into increasing order ***
	    reference: The C Programming Language,
		       Kernighan and Ritchie
		       2nd. edition, page 87.  */

    static void qksort(int[] v, int left, int right)
    {
	int i, last;

	if (left >= right) return;   /* do nothing if array contains
                                        fewer than two elements */

	swap(v, left, (left + right)/2);	/* move partition elem */
	last = left;				/* to v[left] */
	for (i = left+1; i <= right; i++)	/* partition */
            if (v[i] < v[left])
		swap(v, ++last, i);
	swap(v, left, last);			/* restore partition elem */
	qksort(v, left, last-1);
	qksort(v, last+1, right);
    }

    /*  *** swap: interchange v[i] and v[j] */

    static void swap(int[] v, int i, int j)
    {
	int temp;

	temp = v[i];
	v[i] = v[j];
	v[j] = temp;
    }

    static void hfall(int heapnum, int[] key, int[] iheap, int[] heap, int cur)
    {
	int child;

	child = 2*cur;
	while (child <= heapnum) {
		if (child < heapnum &&
		    key[heap[child+1]] < key[heap[child]])
			child++;
		if (key[heap[cur]] > key[heap[child]]) {
			swap(heap, cur, child);
			swap(iheap, heap[cur], heap[child]);
			cur = child;
			child = 2*cur;
		} else
			break;
	}
    }

    static void hrise(int[] key, int[] iheap, int[] heap, int cur)
    {
	int parent;

	parent = cur/2;
	while (parent > 0) {
		if (key[heap[parent]] > key[heap[cur]]) {
			swap(heap, cur, parent);
			swap(iheap, heap[cur], heap[parent]);
			cur = parent;
			parent = cur/2;
		} else
			break;
	}
    }

    static void hcheck(int cnt, int heapnum, int[] key, int[] iheap, int[] heap)
    {
	int cur, parent;

	for (cur=heapnum; cur>1; cur--) {
	    parent = cur/2;
	    if( key[heap[cur]] < key[heap[parent]] ) {
		System.out.println(
		    cnt+": key[heap["+cur+"]] = "+key[heap[cur]]+
		    ", key[heap["+parent+"]] = "+key[heap[parent]]);
	    }
	}
	for (cur=1; cur<=heapnum; cur++) {
		if( iheap[heap[cur]] != cur ) {
			System.out.println(
			    cnt+": heap["+cur+"] = "+heap[cur]+
			    ", iheap["+heap[cur]+"] = "+iheap[heap[cur]]);
		}
	}
    }

    /* compute componentwise maximum of n-vector x */
    double maxv(double[] x, int n) 
    {
	int i;
	double maxv=0.0e0;

	for (i=0; i<n; i++) maxv = MAX(maxv, ABS(x[i]));

	return (maxv);
    }
}

class VALIND {    /* nonzero entry */
        double d;  /* value */
        int    i;  /* row index */
};

