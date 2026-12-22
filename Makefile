SHELL := /bin/bash
R ?= Rscript
export R
export DATA_PATH ?= $(CURDIR)/data
export OUTPUT_PATH ?= $(CURDIR)/output
export REPLICATION_LIBRARY ?= $(CURDIR)/.replication/library
export APM_MAX_THREADS ?= 1
export APM_SEED ?= 9001
# Input data: real or synthetic. The programs and settings are the same for both.
export DRIVER_DATA ?= synthetic
export VWH_DATA ?= real
$(foreach source_var,DRIVER_DATA VWH_DATA,$(if $(filter-out real synthetic,$($(source_var)))$(if $($(source_var)),,empty),$(error $(source_var) must be real or synthetic)))
# Make splits target and prerequisite paths on whitespace.
$(foreach path_var,CURDIR DATA_PATH OUTPUT_PATH REPLICATION_LIBRARY,$(if $(filter 1,$(words $($(path_var)))),,$(error $(path_var) must be a nonempty path without whitespace)))
FIGURE_STATE := $(OUTPUT_PATH)/.replication/stamps
# code/jobs/common.sh applies the same separation to synthetic VWH results.
VWH_STATE := $(OUTPUT_PATH)$(if $(filter synthetic,$(VWH_DATA)),/synthetic_vwh)/.replication/stamps
STAGES := conversion panels panel_reports evals eval_reports decomposition decomp_reports figure_1a_data_prep figure_1a
comma := ,
FORCED := $(subst $(comma), ,$(FORCE))
ifneq ($(filter-out all $(STAGES),$(FORCED)),)
$(error Unknown FORCE stage: $(filter-out all $(STAGES),$(FORCED)))
endif
.DEFAULT_GOAL := figure_1a
# Local jobs share the selected thread allocation; use Slurm for parallel branches.
.NOTPARALLEL:
.PHONY: setup FORCE_RUN vwh-all submit-vwh submit-figure synthetic-data
setup:
	$(R) --vanilla setup.R

# Rewrite the supplied synthetic inputs. Replication does not require this step.
synthetic-data: setup
	$(R) --vanilla code/data/generate_synthetic_drivers.R
	$(R) --vanilla code/data/generate_synthetic_vwh.R

.PHONY: archive
archive: setup
	$(R) --vanilla tools/build_replication_archive.R

# make -n PLAN=1 lists only stages Make would execute and their dependencies.
# The Slurm submitter consumes this same graph without touching completion markers.
define stage
.PHONY: $(1)
$(1): $(4)/$(1).done
$(4)/$(1).done: $(addprefix $(4)/,$(addsuffix .done,$(2))) $(if $(filter all $(1),$(FORCED)),FORCE_RUN) $(3) | setup-once
ifeq ($$(PLAN),1)
	@: $(1) $(2)
else
	bash 'code/jobs/$(1).sh' '$(if $(filter all $(1),$(FORCED)),fresh,resume)'
endif
endef

.PHONY: setup-once
setup-once:
ifneq ($(PLAN),1)
	$(R) --vanilla setup.R
endif

$(eval $(call stage,conversion,,,$(VWH_STATE)))
$(eval $(call stage,panels,conversion,,$(VWH_STATE)))
$(eval $(call stage,panel_reports,panels,,$(VWH_STATE)))
$(eval $(call stage,evals,panels,,$(VWH_STATE)))
$(eval $(call stage,eval_reports,evals,,$(VWH_STATE)))
$(eval $(call stage,decomposition,panels,,$(VWH_STATE)))
$(eval $(call stage,decomp_reports,decomposition,,$(VWH_STATE)))
# Always rebuild the grid and figure so a change of DRIVER_DATA takes effect.
$(eval $(call stage,figure_1a_data_prep,,FORCE_RUN,$(FIGURE_STATE)))
$(eval $(call stage,figure_1a,figure_1a_data_prep,FORCE_RUN,$(FIGURE_STATE)))
vwh-all: panel_reports eval_reports decomp_reports

submit-vwh:
	bash code/jobs/submit_pipeline.sh --target vwh-all $(if $(FORCE),--force '$(FORCE)')
submit-figure:
	bash code/jobs/submit_pipeline.sh --target figure_1a $(if $(FORCE),--force '$(FORCE)')
