#/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#/*                                                                           */
#/*    This file is part of the program RODES                                 */
#/*                                                                           */
#/*    an implementation of a Column Generation approach to solve the         */
#/*    Generalized Min Cost Flow problem.                                     */
#/*                                                                           */
#/*    Copyright (C) 2024-  Discrete Optimization Group, TU Darmstadt         */
#/*                                                                           */
#/*                                                                           */
#/*    Based on SCIP  --- Solving Constraint Integer Programs                 */
#/*    Copyright (c) 2002-2024 Zuse Institute Berlin (ZIB)                    */
#/*                                                                           */
#/*    Both are licensed under the Apache License, Version 2.0.               */
#/*                                                                           */
#/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#----------------------------------------------------------------------------
# paths
#----------------------------------------------------------------------------

# SCIP_PATH is an enivironment variable that should be set outside
# this makefile and point to the main directory of SCIP.

SCIPDIR         =       $(SCIP_PATH)
SCIPREALPATH	=	$(realpath $(SCIPDIR))


# use bliss as default for symmetry computation
override SYM		=	sbliss

#-----------------------------------------------------------------------------
# include default project Makefile from SCIP
#-----------------------------------------------------------------------------

include $(SCIPDIR)/make/make.project
-include $(SCIPDIR)/make/local/make.$(HOSTNAME)
-include $(SCIPDIR)/make/local/make.$(HOSTNAME).$(COMP)
-include $(SCIPDIR)/make/local/make.$(HOSTNAME).$(COMP).$(OPT)

#-----------------------------------------------------------------------------
# basic definitions
#-----------------------------------------------------------------------------

VERSION		=	1.1
TEST		=	short

# overwrite flags for dependencies
DFLAGS          =       -MMD
CXXFLAGS       +=      -std=c++11

#-----------------------------------------------------------------------------
# main program
#-----------------------------------------------------------------------------

MAINNAME	=	gmcf
MAINOBJ		=	heur_greedypaths.o \
					pricer_dynamicpr.o \
					generate_model.o \
					probdata_gmcf.o \
					main.o \

MAINSRC		=	$(addprefix $(SRCDIR)/,$(MAINOBJ:.o=.cpp))

MAIN		=	$(MAINNAME).$(BASE).$(LPS)$(EXEEXTENSION)
MAINFILE	=	$(BINDIR)/$(MAIN)
MAINSHORTLINK	=	$(BINDIR)/$(MAINNAME)
MAINOBJFILES	=	$(addprefix $(OBJDIR)/,$(MAINOBJ))

#-----------------------------------------------------------------------------
# general rules
#-----------------------------------------------------------------------------

# running the makefile without arguments will build everything
.PHONY: all
all:            $(SCIPDIR) $(MAINFILE) $(MAINSHORTLINK)

# create directory for objective files
$(OBJDIR):
		@-mkdir -p $(OBJDIR)

# create directory for binaries
$(BINDIR):
		@-mkdir -p $(BINDIR)

# possibly compile SCIP
.PHONY: scip
scip:
		@$(MAKE) -C $(SCIPDIR) libs $^

# create documention
.PHONY: doc
doc:
		cd doc; $(DOXY) $(MAINNAME).dxy

# call lint code checker on source files
.PHONY: lint
lint:		$(MAINSRC)
		-rm -f lint.out
		$(SHELL) -ec 'for i in $^; \
			do \
			echo $$i; \
			$(LINT) -I$(SCIPREALPATH) -I$(SCIPREALPATH)/lint main-gcc.lnt +os\(lint.out\) -u -zero \
			$(USRFLAGS) $(FLAGS) -I/usr/include -UNDEBUG -USCIP_WITH_READLINE -USCIP_ROUNDING_FE -D_BSD_SOURCE $$i; \
			done'

# call pclint code checker on source files
.PHONY: pclint
pclint:		$(MAINSRC)
		-rm -f pclint.out
ifeq ($(FILES),)
		@$(SHELL) -ec 'echo "-> running pclint ..."; \
			for i in $^; \
			do \
				echo $$i; \
				$(PCLINT) -I$(SCIPREALPATH) -I$(SCIPREALPATH)/pclint main-gcc.lnt +os\(pclint.out\) -b -u -zero \
				$(USRFLAGS) $(FLAGS) $(SDPIINC) -uNDEBUG -uSCIP_WITH_READLINE -uSCIP_ROUNDING_FE -D_BSD_SOURCE $$i; \
			done'
else
		@$(SHELL) -ec  'echo "-> running pclint on specified files ..."; \
			for i in $(FILES); \
			do \
				echo $$i; \
				$(PCLINT) -I$(SCIPREALPATH) -I$(SCIPREALPATH)/pclint main-gcc.lnt +os\(pclint.out\) -b -u -zero \
				$(USRFLAGS) $(FLAGS) $(SDPIINC) -uNDEBUG -uSCIP_WITH_READLINE -uSCIP_ROUNDING_FE -D_BSD_SOURCE $$i; \
			done'
endif

# clean all objective files
.PHONY: clean
clean:		$(OBJDIR)
ifneq ($(OBJDIR),)
		@-(rm -f $(OBJDIR)/*.o && rm -f $(OBJDIR)/*.d && rmdir $(OBJDIR));
		@echo "-> remove objective files"
endif

# create tags
.PHONY: tags
tags:
		rm -f TAGS; etags src/*.cpp src/*.h $(SCIPDIR)/src/*/*.c $(SCIPDIR)/src/*/*.h --output=TAGS; sed 's!\#undef .*!!g' TAGS > tags; mv tags TAGS

# run tests
.PHONY: test
test:		$(MAINFILE)
		cd check; \
		$(SHELL) ./check.sh $(TEST) $(MAINFILE) $(SETTINGS) $(notdir $(MAINFILE)).$(HOSTNAME) $(TIME) $(NODES) $(MEM) $(DISPFREQ) $(CONTINUE) $(LOCK) $(VERSION) $(LPS) $(USEBESTSOL) $(SETCUTOFF);

# run tests on cluster
.PHONY: testcluster
testcluster:	$(MAINFILE)
		cd check; \
		$(SHELL) ./check_cluster.sh $(TEST) $(MAINFILE) $(SETTINGS) $(notdir $(MAINFILE)).$(HOSTNAME) $(TIME) $(NODES) $(MEM) \
		$(DISPFREQ) $(VERSION) $(LPS) $(SETCUTOFF) $(QUEUE) $(PPN) $(CLIENTTMPDIR) $(EXCLUSIVE);

#-----------------------------------------------------------------------------
# project rules
#-----------------------------------------------------------------------------

# turn off output unless VERBOSE is true
ifeq ($(VERBOSE),false)
.SILENT:	$(MAINFILE) $(MAINOBJFILES) $(MAINSHORTLINK)
endif

# main target
$(MAINFILE):	$(BINDIR) $(OBJDIR) $(SCIPLIBFILE) $(LPILIBFILE) $(NLPILIBFILE) $(MAINOBJFILES)
		@echo "-> linking $@"
		$(LINKCXX) $(MAINOBJFILES) $(LINKCXXSCIPALL) $(LINKCXX_o)$@

# create short link
$(MAINSHORTLINK): $(MAINFILE)
		@rm -f $@
		cd $(dir $@) && ln -s $(notdir $(MAINFILE)) $(notdir $@)

# rules to build objective files from source code
$(OBJDIR)/%.o:	$(SRCDIR)/%.c
		@echo "-> compiling $@"
		$(CC) $(FLAGS) $(OFLAGS) $(BINOFLAGS) $(CFLAGS) $(DFLAGS) -c $< $(CC_o)$@

$(OBJDIR)/%.o:	$(SRCDIR)/%.cpp
		@echo "-> compiling $@"
		$(CXX) $(FLAGS) $(OFLAGS) $(BINOFLAGS) $(CXXFLAGS) $(DFLAGS) -c $< $(CXX_o)$@

#---- EOF --------------------------------------------------------------------
