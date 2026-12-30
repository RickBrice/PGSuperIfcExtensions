///////////////////////////////////////////////////////////////////////
// IFC Extension for PGSuper
// Copyright © 1999-2026  Washington State Department of Transportation
//                        Bridge and Structures Office
//
// This program is free software; you can redistribute it and/or modify
// it under the terms of the Alternate Route Open Source License as
// published by the Washington State Department of Transportation,
// Bridge and Structures Office.
//
// This program is distributed in the hope that it will be useful, but
// distribution is AS IS, WITHOUT ANY WARRANTY; without even the implied
// warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See
// the Alternate Route Open Source License for more details.
//
// You should have received a copy of the Alternate Route Open Source
// License along with this program; if not, write to the Washington
// State Department of Transportation, Bridge and Structures Office,
// P.O. Box  47340, Olympia, WA 98503, USA or e-mail
// Bridge_Support@wsdot.wa.gov
///////////////////////////////////////////////////////////////////////
#include "stdafx.h"
#include "IfcTargets.h"
#include "IfcExtensionRegistry.h"
#include "IfcExporter.h"
#include "SteelSpecifications.h"
#include "BarShape.h"

#include <IFace/Bridge.h>
#include <IFace/Project.h>
#include <IFace/Intervals.h>
#include <IFace/PointOfInterest.h>
#include <IFace/AnalysisResults.h>
#include <EAF/EAFDisplayUnits.h>
#include <PsgLib/BridgeDescription2.h>
#include <PsgLib/GirderLabel.h>
#include <PsgLib/TrafficBarrierEntry.h>
#include <PsgLib/BearingData2.h>

#include <limits>

#include <algorithm>
#include <chrono>
#include <format>
#include <sstream>

namespace
{
   using DU = ExportUnit;

   Float64 pier_skew(std::shared_ptr<WBFL::EAF::Broker> pBroker, PierIndexType pierIdx)
   {
      GET_IFACE2(pBroker, IBridge, pBridge);
      CComPtr<IAngle> angle;
      pBridge->GetPierSkew(pierIdx, &angle);
      Float64 skew;
      angle->get_Value(&skew);
      return skew;
   }

   // f'c formatted in display units, as Pset_ConcreteElementGeneral.StrengthClass
   std::string strength_class(std::shared_ptr<WBFL::EAF::Broker> pBroker, Float64 fc)
   {
      USES_CONVERSION;
      GET_IFACE2(pBroker, IEAFDisplayUnits, pDisplayUnits);
      return std::string(T2A(::FormatDimension(fc, pDisplayUnits->GetStressUnit())));
   }

   // perimeter and area of the plan outline of the deck slab
   std::pair<Float64, Float64> slab_outline(std::shared_ptr<WBFL::EAF::Broker> pBroker)
   {
      GET_IFACE2(pBroker, IBridge, pBridge);
      CComPtr<IPoint2dCollection> points;
      pBridge->GetSlabPerimeter(50/*points along each edge*/, pgsTypes::pcGlobal, &points);

      IndexType nPoints;
      points->get_Count(&nPoints);
      std::vector<std::pair<Float64, Float64>> xy;
      for (IndexType i = 0; i < nPoints; i++)
      {
         CComPtr<IPoint2d> point;
         points->get_Item(i, &point);
         Float64 x, y;
         point->Location(&x, &y);
         xy.emplace_back(x, y);
      }

      Float64 perimeter = 0, area = 0;
      for (size_t i = 0; i < xy.size(); i++)
      {
         const auto& [x1, y1] = xy[i];
         const auto& [x2, y2] = xy[(i + 1) % xy.size()]; // closed outline
         perimeter += sqrt((x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1));
         area += x1 * y2 - x2 * y1;
      }
      return { perimeter, fabs(area) / 2 };
   }

   // the railing system on the barrier's side of the bridge
   const CRailingSystem* railing_system(const ExportContext& c)
   {
      GET_IFACE2(c.broker, IBridgeDescription, pIBridgeDesc);
      const auto* pBridgeDesc = pIBridgeDesc->GetBridgeDescription();
      return (c.barrier_side == pgsTypes::tboLeft ? pBridgeDesc->GetLeftRailingSystem() : pBridgeDesc->GetRightRailingSystem());
   }

   // the exterior barrier of the railing system on one side of the bridge, or nullptr
   const TrafficBarrierEntry* exterior_barrier(const ExportContext& c)
   {
      return railing_system(c)->GetExteriorRailing();
   }

   // the barrier's concrete is its railing system's, not the deck's
   Float64 barrier_fc(const ExportContext& c) { GET_IFACE2(c.broker, IMaterials, pMaterials); return pMaterials->GetRailingSystemFc28(c.barrier_side); }

   // the released segment mid-span point of interest, where cambers are reported
   pgsPointOfInterest released_midspan(std::shared_ptr<WBFL::EAF::Broker> pBroker, const CSegmentKey& segmentKey)
   {
      GET_IFACE2(pBroker, IPointOfInterest, pPoi);
      PoiList vPoi;
      pPoi->GetPointsOfInterest(segmentKey, POI_RELEASED_SEGMENT | POI_5L, &vPoi);
      return vPoi.front();
   }

   // a project property, or no value if it's empty
   ExportValue project_text(LPCTSTR text)
   {
      USES_CONVERSION;
      std::string value(T2A(text));
      return value.empty() ? ExportValue::NoValue() : ExportValue(value);
   }

   // a bar cover, or absent if the bar doesn't have one
   ExportValue bar_cover(const std::optional<Float64>& cover)
   {
      return cover ? ExportValue(*cover) : ExportValue::Absent();
   }

   // The bar's bend shape (BarDefinition::shape_code), or absent for a bar without one, so its shape's property set isn't written
   bool has_bend_shape(const ExportContext& c)
   {
      return c.bar && !c.bar->shape_code.empty();
   }

   template <typename T>
   ExportValue bend_shape_value(const ExportContext& c, const T& value)
   {
      return has_bend_shape(c) ? ExportValue(value) : ExportValue::Absent();
   }

   // A dimension of the bar's bend shape (e.g. "DimensionB"), or absent if the shape doesn't have it
   ExportValue bar_dimension(const ExportContext& c, const char* name)
   {
      if (!has_bend_shape(c))
         return ExportValue::Absent();
      auto found = c.bar->shape_dimensions.find(name);
      return found == c.bar->shape_dimensions.end() ? ExportValue::Absent() : ExportValue(found->second);
   }

   Float64 deck_fc(const ExportContext& c) { GET_IFACE2(c.broker, IMaterials, pMaterials); return pMaterials->GetDeckFc28(); }
   Float64 deck_max_aggregate_size(const ExportContext& c) { GET_IFACE2(c.broker, IMaterials, pMaterials); return pMaterials->GetDeckMaxAggrSize(); }

   // The support condition of a pier (its boundary condition): "Fixed" for a hinge, "Expansion" for a roller.
   // Continuous and integral connections are "Continuous" on a diaphragm (integral ones are exported as continuous for now,
   // see devdocs/IfcImportPlan.md, Phase 2) and "Fixed" on a bearing (PGSuper's analysis pins the girders there); an integral
   // abutment is "Fixed"
   std::string support_condition(const ExportContext& c, bool bDiaphragm)
   {
      GET_IFACE2(c.broker, IBridgeDescription, pIBridgeDesc);
      const CPierData2* pPier = pIBridgeDesc->GetBridgeDescription()->GetPier(c.pier);
      if (pPier->IsBoundaryPier())
      {
         if (pPier->GetBoundaryConditionType() == pgsTypes::bctHinge)
            return "Fixed";
         if (pPier->GetBoundaryConditionType() == pgsTypes::bctRoller)
            return "Expansion";
      }
      return bDiaphragm && !pPier->IsAbutment() ? "Continuous" : "Fixed";
   }
}

const std::vector<TargetDef>& GetTargetDefs()
{
   static const std::vector<TargetDef> targets{
      //
      // Bridge
      //
      { .name = "project.job_number", .element = ElementKind::Project, .kind = ValueKind::Text, .description = "job number (project properties)",
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IProjectProperties, pProps); return project_text(pProps->GetJobNumber()); } },
      { .name = "project.export_date", .element = ElementKind::Project, .kind = ValueKind::Text, .description = "date of the export (YYYY-MM-DD, for IfcDate)",
        .get = [](const ExportContext& c)
         {
            auto today = std::chrono::floor<std::chrono::days>(std::chrono::system_clock::now());
            return ExportValue(std::format("{:%Y-%m-%d}", today));
         } },
      { .name = "bridge.number_of_spans", .element = ElementKind::Bridge, .kind = ValueKind::Count, .description = "number of spans",
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IBridge, pBridge); return ExportValue((Int64)pBridge->GetSpanCount()); } },
      { .name = "bridge.length", .element = ElementKind::Bridge, .kind = ValueKind::Length, .description = "bridge length", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IBridge, pBridge); return ExportValue(pBridge->GetLength()); } },
      { .name = "bridge.roadway_width", .element = ElementKind::Bridge, .kind = ValueKind::Length, .description = "roadway width at the start of the bridge", .display_unit = DU::SpanLength, .display_round = 0.1,
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IBridge, pBridge); return ExportValue(pBridge->GetCurbToCurbWidth(0.0)); } },
      { .name = "bridge.start_station", .element = ElementKind::Bridge, .kind = ValueKind::Length, .description = "station of the start of the bridge", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IBridge, pBridge); return ExportValue(pBridge->GetPierStation(0)); } },
      { .name = "bridge.end_station", .element = ElementKind::Bridge, .kind = ValueKind::Length, .description = "station of the end of the bridge", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IBridge, pBridge); return ExportValue(pBridge->GetPierStation(pBridge->GetSpanCount())); } },
      { .name = "bridge.max_skew", .element = ElementKind::Bridge, .kind = ValueKind::Angle, .description = "largest pier skew", .display_unit = DU::Angle, .display_round = 0.0001,
        .get = [](const ExportContext& c)
         {
            // the last pier isn't included, as in the exporter this replaces
            GET_IFACE2(c.broker, IBridge, pBridge);
            Float64 skew = 0;
            for (PierIndexType i = 0; i < pBridge->GetSpanCount(); i++)
            {
               Float64 pier = pier_skew(c.broker, i);
               if (std::fabs(skew) < std::fabs(pier))
                  skew = pier;
            }
            return ExportValue(skew);
         } },
      { .name = "bridge.name", .element = ElementKind::Bridge, .kind = ValueKind::Text, .description = "bridge name (project properties)",
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IProjectProperties, pProps); return project_text(pProps->GetBridgeName()); } },
      { .name = "bridge.id", .element = ElementKind::Bridge, .kind = ValueKind::Text, .description = "bridge identification (project properties)",
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IProjectProperties, pProps); return project_text(pProps->GetBridgeID()); } },
      { .name = "bridge.design_live_load", .element = ElementKind::Bridge, .kind = ValueKind::Text, .description = "design vehicular live load",
        .get = [](const ExportContext& c)
         {
            USES_CONVERSION;
            GET_IFACE2(c.broker, ILiveLoads, pLiveLoads);
            if (!pLiveLoads->IsLiveLoadDefined(pgsTypes::lltDesign))
               return ExportValue::Absent();
            return ExportValue(std::string(T2A(pLiveLoads->GetLiveLoadNames(pgsTypes::lltDesign).front().c_str())));
         } },

      //
      // Piers and abutments
      //
      { .name = "pier.station", .element = ElementKind::Pier, .kind = ValueKind::Length, .description = "station of the CL pier", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IBridge, pBridge); return ExportValue(pBridge->GetPierStation(c.pier)); } },
      { .name = "pier.skew", .element = ElementKind::Pier, .kind = ValueKind::Angle, .description = "pier skew", .display_unit = DU::Angle, .display_round = 0.0001,
        .get = [](const ExportContext& c) { return ExportValue(pier_skew(c.broker, c.pier)); } },

      //
      // Girders (one IfcBeam per segment)
      //
      { .name = "girder.designation", .element = ElementKind::Girder, .kind = ValueKind::Text, .description = "girder designation (e.g. \"Span 1, Girder 2\")",
        .get = [](const ExportContext& c)
         {
            USES_CONVERSION;
            pgsAutoGirderLabel autoLabel;
            pgsGirderLabel::UseAlphaLabel(false);
            return ExportValue(std::string(T2A(SEGMENT_LABEL(c.segment))));
         } },
      { .name = "girder.type_names", .element = ElementKind::Girder, .kind = ValueKind::TextList, .description = "girder type name",
        .get = [](const ExportContext& c) { USES_CONVERSION; GET_IFACE2(c.broker, IBridgeDescription, pIBridgeDesc); return ExportValue(std::string(T2A(pIBridgeDesc->GetGirder(c.segment)->GetGirderName()))); } },
      { .name = "girder.family_name", .element = ElementKind::Girder, .kind = ValueKind::Text, .description = "girder family (e.g. I-Beam)",
        .get = [](const ExportContext& c) { USES_CONVERSION; GET_IFACE2(c.broker, IBridgeDescription, pIBridgeDesc); return ExportValue(std::string(T2A(pIBridgeDesc->GetBridgeDescription()->GetGirderFamilyName()))); } },
      { .name = "girder.fc", .element = ElementKind::Girder, .kind = ValueKind::Stress, .description = "girder concrete strength, f'c", .display_unit = DU::Stress,
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IMaterials, pMaterials); return ExportValue(pMaterials->GetSegmentFc28(c.segment)); } },
      { .name = "girder.fci", .element = ElementKind::Girder, .kind = ValueKind::Stress, .description = "girder concrete strength at release, f'ci", .display_unit = DU::Stress,
        .get = [](const ExportContext& c)
         {
            GET_IFACE2(c.broker, IIntervals, pIntervals);
            GET_IFACE2(c.broker, IMaterials, pMaterials);
            return ExportValue(pMaterials->GetSegmentFc(c.segment, pIntervals->GetPrestressReleaseInterval(c.segment)));
         } },
      { .name = "girder.strength_class", .element = ElementKind::Girder, .kind = ValueKind::Text, .description = "girder concrete strength class",
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IMaterials, pMaterials); return ExportValue(strength_class(c.broker, pMaterials->GetSegmentFc28(c.segment))); } },
      { .name = "girder.max_aggregate_size", .element = ElementKind::Girder, .kind = ValueKind::Length, .description = "girder concrete maximum aggregate size", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IMaterials, pMaterials); return ExportValue(pMaterials->GetSegmentMaxAggrSize(c.segment)); } },
      { .name = "girder.assembly_place", .element = ElementKind::Girder, .kind = ValueKind::Text, .description = "girder assembly place (e.g. FACTORY)" },
      { .name = "girder.casting_method", .element = ElementKind::Girder, .kind = ValueKind::Text, .description = "girder casting method (e.g. PRECAST)" },
      { .name = "girder.span", .element = ElementKind::Girder, .kind = ValueKind::Length, .description = "girder span length", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IBridge, pBridge); return ExportValue(pBridge->GetSegmentSpanLength(c.segment)); } },
      { .name = "girder.slope", .element = ElementKind::Girder, .kind = ValueKind::Angle, .description = "girder slope angle", .display_unit = DU::Angle,
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IBridge, pBridge); return ExportValue(atan(pBridge->GetSegmentSlope(c.segment))); } },
      { .name = "girder.roll", .element = ElementKind::Girder, .kind = ValueKind::Angle, .description = "girder roll angle", .display_unit = DU::Angle,
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IGirder, pGirder); return ExportValue(atan(pGirder->GetOrientation(c.segment))); } },
      { .name = "girder.batter", .element = ElementKind::Girder, .kind = ValueKind::Angle, .description = "girder end batter", .display_unit = DU::Angle,
        .get = [](const ExportContext& c)
         {
            if (!c.options->batter_ends)
               return ExportValue(0.0);
            GET_IFACE2(c.broker, IBridge, pBridge);
            return ExportValue(atan(pBridge->GetSegmentSlope(c.segment)));
         } },
      { .name = "girder.bunk_point", .element = ElementKind::Girder, .kind = ValueKind::Length, .description = "girder hauling support location", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c)
         {
            GET_IFACE2(c.broker, IBridgeDescription, pBridgeDesc);
            const auto& hauling = pBridgeDesc->GetBridgeDescription()->GetGirderGroup(c.segment.groupIndex)->GetGirder(c.segment.girderIndex)->GetSegment(c.segment.segmentIndex)->HandlingData;
            return ExportValue(std::max(hauling.LeadingSupportPoint, hauling.TrailingSupportPoint));
         } },
      { .name = "girder.jacking_stress", .element = ElementKind::Girder, .kind = ValueKind::Stress, .description = "jacking stress of the permanent strands", .display_unit = DU::Stress,
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IStrandGeometry, pStrandGeom); return ExportValue(pStrandGeom->GetJackingStress(c.segment, pgsTypes::Permanent)); } },
      { .name = "girder.camber_ratio", .element = ElementKind::Girder, .kind = ValueKind::Ratio, .description = "camber at release divided by the girder length",
        .needs_analysis = true, .get = [](const ExportContext& c)
         {
            if (!c.options->include_camber)
               return ExportValue::NoValue();

            GET_IFACE2(c.broker, IGirder, pGirder);
            GET_IFACE2(c.broker, IIntervals, pIntervals);
            GET_IFACE2(c.broker, IProductForces, pProduct);
            GET_IFACE2(c.broker, IBridge, pBridge);
            auto poi = released_midspan(c.broker, c.segment);
            auto releaseIntervalIdx = pIntervals->GetPrestressReleaseInterval(c.segment);
            auto bat = pProduct->GetBridgeAnalysisType(pgsTypes::Minimize); // the greatest downward deflection
            Float64 ps = pProduct->GetDeflection(releaseIntervalIdx, pgsTypes::pftPretension, poi, bat, rtCumulative, false);
            Float64 girder = pProduct->GetDeflection(releaseIntervalIdx, pgsTypes::pftGirder, poi, bat, rtCumulative, false);
            return ExportValue((ps + girder + pGirder->GetPrecamber(c.segment)) / pBridge->GetSegmentPlanLength(c.segment));
         } },
      { .name = "girder.camber_at_release", .element = ElementKind::Girder, .kind = ValueKind::Length, .description = "camber at release", .display_unit = DU::Deflection,
        .needs_analysis = true, .get = [](const ExportContext& c) { GET_IFACE2(c.broker, ICamber, pCamber); return ExportValue(pCamber->GetInitialCamber(released_midspan(c.broker, c.segment))); } },
      { .name = "girder.camber_after_losses", .element = ElementKind::Girder, .kind = ValueKind::Length, .description = "excess camber", .display_unit = DU::Deflection,
        .needs_analysis = true, .get = [](const ExportContext& c) { GET_IFACE2(c.broker, ICamber, pCamber); return ExportValue(pCamber->GetExcessCamber(released_midspan(c.broker, c.segment), pgsTypes::CreepTime::Max)); } },
      { .name = "girder.screed_camber", .element = ElementKind::Girder, .kind = ValueKind::Length, .description = "screed camber", .display_unit = DU::Deflection,
        .needs_analysis = true, .get = [](const ExportContext& c) { GET_IFACE2(c.broker, ICamber, pCamber); return ExportValue(pCamber->GetScreedCamber(released_midspan(c.broker, c.segment), pgsTypes::CreepTime::Max)); } },
      // Qto_BeamBaseQuantities. Simple sections are assumed (no end blocks or variable depth)
      { .name = "girder.length", .element = ElementKind::Girder, .kind = ValueKind::Length, .description = "girder plan length", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IBridge, pBridge); return ExportValue(pBridge->GetSegmentPlanLength(c.segment)); } },
      { .name = "girder.cross_section_area", .element = ElementKind::Girder, .kind = ValueKind::Area, .description = "girder cross section area at mid-span", .display_unit = DU::SmallArea,
        .get = [](const ExportContext& c)
         {
            GET_IFACE2(c.broker, IIntervals, pIntervals);
            GET_IFACE2(c.broker, ISectionProperties, pSectProps);
            return ExportValue(pSectProps->GetAg(pIntervals->GetPrestressReleaseInterval(c.segment), released_midspan(c.broker, c.segment)));
         } },
      { .name = "girder.outer_surface_area", .element = ElementKind::Girder, .kind = ValueKind::Area, .description = "girder outer surface area (length times perimeter)", .display_unit = DU::BigArea,
        .get = [](const ExportContext& c)
         {
            GET_IFACE2(c.broker, IBridge, pBridge);
            GET_IFACE2(c.broker, ISectionProperties, pSectProps);
            return ExportValue(pBridge->GetSegmentPlanLength(c.segment) * pSectProps->GetPerimeter(released_midspan(c.broker, c.segment)));
         } },
      { .name = "girder.gross_weight", .element = ElementKind::Girder, .kind = ValueKind::Mass, .description = "girder mass (weight and mass are the same in IfcQuantityWeight)", .display_unit = DU::Mass,
        .get = [](const ExportContext& c)
         {
            GET_IFACE2(c.broker, ISectionProperties, pSectProps);
            return ExportValue(pSectProps->GetSegmentWeight(c.segment) / WBFL::Units::System::GetGravitationalAcceleration());
         } },

      //
      // Deck
      //
      { .name = "deck.gross_depth", .element = ElementKind::Deck, .kind = ValueKind::Length, .description = "deck gross depth" },
      { .name = "deck.fc", .element = ElementKind::Deck, .kind = ValueKind::Stress, .description = "deck concrete strength, f'c", .display_unit = DU::Stress,
        .get = [](const ExportContext& c) { return ExportValue(deck_fc(c)); } },
      { .name = "deck.strength_class", .element = ElementKind::Deck, .kind = ValueKind::Text, .description = "deck concrete strength class",
        .get = [](const ExportContext& c) { return ExportValue(strength_class(c.broker, deck_fc(c))); } },
      { .name = "deck.length", .element = ElementKind::Deck, .kind = ValueKind::Length, .description = "deck length (bridge length)", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IBridge, pBridge); return ExportValue(pBridge->GetLength()); } },
      { .name = "deck.depth", .element = ElementKind::Deck, .kind = ValueKind::Length, .description = "deck gross depth (input)", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { GET_IFACE2(c.broker, IBridgeDescription, pIBridgeDesc); return ExportValue(pIBridgeDesc->GetBridgeDescription()->GetDeckDescription()->GrossDepth); } },
      // the top layer of the deck that's in its dead load but not its section (usBridge SacrificialWearingThickness).
      // PGSuper's is 0 with an overlay that isn't a future overlay
      { .name = "deck.sacrificial_depth", .element = ElementKind::Deck, .kind = ValueKind::Length, .description = "deck sacrificial depth", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c)
        {
           GET_IFACE2(c.broker, IBridge, pBridge);
           return pBridge->GetDeckType() == pgsTypes::sdtNone ? ExportValue::Absent() : ExportValue(pBridge->GetSacrificalDepth());
        } },
      { .name = "deck.perimeter", .element = ElementKind::Deck, .kind = ValueKind::Length, .description = "perimeter of the deck plan outline", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c) { return ExportValue(slab_outline(c.broker).first); } },
      { .name = "deck.gross_area", .element = ElementKind::Deck, .kind = ValueKind::Area, .description = "area of the deck plan outline", .display_unit = DU::BigArea,
        .get = [](const ExportContext& c) { return ExportValue(slab_outline(c.broker).second); } },
      { .name = "deck.max_aggregate_size", .element = ElementKind::Deck, .kind = ValueKind::Length, .description = "deck concrete maximum aggregate size", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { return ExportValue(deck_max_aggregate_size(c)); } },

      //
      // Barriers (PGSuper assumes they are the same concrete as the deck)
      //
      { .name = "barrier.fc", .element = ElementKind::Barrier, .kind = ValueKind::Stress, .description = "barrier concrete strength, f'c", .display_unit = DU::Stress,
        .get = [](const ExportContext& c) { return ExportValue(barrier_fc(c)); } },
      { .name = "barrier.strength_class", .element = ElementKind::Barrier, .kind = ValueKind::Text, .description = "barrier concrete strength class",
        .get = [](const ExportContext& c) { return ExportValue(strength_class(c.broker, barrier_fc(c))); } },
      { .name = "barrier.type", .element = ElementKind::Barrier, .kind = ValueKind::Text, .description = "exterior barrier (traffic barrier library entry)",
        .get = [](const ExportContext& c)
         {
            USES_CONVERSION;
            const auto* pBarrier = exterior_barrier(c);
            return pBarrier ? ExportValue(std::string(T2A(pBarrier->GetName().c_str()))) : ExportValue::NoValue();
         } },
      { .name = "barrier.height", .element = ElementKind::Barrier, .kind = ValueKind::Length, .description = "exterior barrier height above the top of the deck (from its shape)", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c)
         {
            const auto* pBarrier = exterior_barrier(c);
            if (!pBarrier)
               return ExportValue::NoValue();

            CComPtr<IPoint2dCollection> points;
            pBarrier->GetBarrierPoints(&points);
            IndexType nPoints;
            points->get_Count(&nPoints);
            if (nPoints == 0)
               return ExportValue::NoValue();

            // the shape's origin is the top of the deck at its edge. The shape can extend below it, along the edge of the deck
            Float64 ymax = std::numeric_limits<Float64>::lowest();
            for (IndexType i = 0; i < nPoints; i++)
            {
               CComPtr<IPoint2d> point;
               points->get_Item(i, &point);
               Float64 y;
               point->get_Y(&y);
               ymax = std::max(ymax, y);
            }
            return ExportValue(ymax);
         } },
      { .name = "barrier.max_aggregate_size", .element = ElementKind::Barrier, .kind = ValueKind::Length, .description = "barrier concrete maximum aggregate size", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { return ExportValue(railing_system(c)->Concrete.MaxAggregateSize); } },

      //
      // Strands (IfcTendon) and their material
      //
      { .name = "tendon.fy", .element = ElementKind::Tendon, .kind = ValueKind::Stress, .description = "strand yield strength", .display_unit = DU::Stress,
        .get = [](const ExportContext& c) { return ExportValue(c.strand->GetYieldStrength()); } },
      { .name = "tendon.fpu", .element = ElementKind::Tendon, .kind = ValueKind::Stress, .description = "strand ultimate strength", .display_unit = DU::Stress,
        .get = [](const ExportContext& c) { return ExportValue(c.strand->GetUltimateStrength()); } },
      { .name = "tendon.grade", .element = ElementKind::Tendon, .kind = ValueKind::Text, .description = "strand grade (e.g. ASTM A416 Grade 270)",
        .get = [](const ExportContext& c)
         {
            // ASTM A416 is for low relaxation Grade 250 and 270 strand. PGSuper also has stress relieved strand and Grade 300
            USES_CONVERSION;
            return ExportValue(std::string("ASTM A416 Grade ") + T2A(WBFL::Materials::PsStrand::GetGrade(c.strand->GetGrade(), true/*US units*/).c_str()));
         } },
      { .name = "tendon.diameter", .element = ElementKind::Tendon, .kind = ValueKind::Length, .description = "strand nominal diameter", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { return ExportValue(c.strand->GetNominalDiameter()); } },
      { .name = "tendon.tension_force", .element = ElementKind::Tendon, .kind = ValueKind::Force, .description = "jacking force of the strand (Pjack / number of strands of its type)",
        .get = [](const ExportContext& c)
         {
            GET_IFACE2(c.broker, IStrandGeometry, pStrandGeom);
            auto nStrands = pStrandGeom->GetStrandCount(c.segment, c.strand_type);
            return nStrands == 0 ? ExportValue::Absent() : ExportValue(pStrandGeom->GetPjack(c.segment, c.strand_type) / nStrands);
         } },
      { .name = "tendon.corrosion_treatment", .element = ElementKind::Tendon, .kind = ValueKind::Text, .description = "strand corrosion treatment (NONE or EPOXYCOATED)",
        .get = [](const ExportContext& c) { return ExportValue(std::string(c.strand->GetCoating() == WBFL::Materials::PsStrand::Coating::None ? "NONE" : "EPOXYCOATED")); } },
      { .name = "tendon.status", .element = ElementKind::Tendon, .kind = ValueKind::Text, .description = "strand status (TEMPORARY for temporary strands, else NEW)",
        .get = [](const ExportContext& c) { return ExportValue(std::string(c.strand_type == pgsTypes::Temporary ? "TEMPORARY" : "NEW")); } },
      { .name = "tendon.debond_start", .element = ElementKind::Tendon, .kind = ValueKind::Length, .description = "debond length at the start of a debonded strand", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c)
         {
            // only with usBridge classification, as in the exporter this replaces
            if (!c.options->classify)
               return ExportValue::Absent();
            GET_IFACE2(c.broker, IStrandGeometry, pStrandGeom);
            const auto bond = pStrandGeom->GetBondedRegion(c.segment, c.strand_index, c.strand_type, nullptr);
            return bond ? ExportValue(bond->Start) : ExportValue::Absent();
         } },
      { .name = "tendon.debond_end", .element = ElementKind::Tendon, .kind = ValueKind::Length, .description = "debond length at the end of a debonded strand", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c)
         {
            if (!c.options->classify)
               return ExportValue::Absent();
            GET_IFACE2(c.broker, IStrandGeometry, pStrandGeom);
            const auto bond = pStrandGeom->GetBondedRegion(c.segment, c.strand_index, c.strand_type, nullptr);
            if (!bond)
               return ExportValue::Absent();
            // the bonded region is measured from the start of the segment
            GET_IFACE2(c.broker, IBridge, pBridge);
            return ExportValue(pBridge->GetSegmentLength(c.segment) - bond->End);
         } },
      { .name = "tendon.debond_midspan_to_start", .element = ElementKind::Tendon, .kind = ValueKind::Length, .description = "debonded length from mid-span toward the start of a temporary strand", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c)
         {
            // assumes the WSDOT detail: temporary top strands are debonded except for their end 10 ft
            if (c.strand_type != pgsTypes::Temporary)
               return ExportValue::Absent();
            GET_IFACE2(c.broker, IBridge, pBridge);
            return ExportValue(pBridge->GetSegmentPlanLength(c.segment) / 2 - WBFL::Units::ConvertToSysUnits(10.0, WBFL::Units::Measure::Feet));
         } },
      { .name = "tendon.debond_midspan_to_end", .element = ElementKind::Tendon, .kind = ValueKind::Length, .description = "debonded length from mid-span toward the end of a temporary strand", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c)
         {
            if (c.strand_type != pgsTypes::Temporary)
               return ExportValue::Absent();
            GET_IFACE2(c.broker, IBridge, pBridge);
            return ExportValue(pBridge->GetSegmentPlanLength(c.segment) / 2 - WBFL::Units::ConvertToSysUnits(10.0, WBFL::Units::Measure::Feet));
         } },

      //
      // Reinforcing bar material
      //
      { .name = "rebar.fy", .element = ElementKind::Rebar, .kind = ValueKind::Stress, .description = "reinforcing bar yield strength", .display_unit = DU::Stress,
        .get = [](const ExportContext& c) { return ExportValue(c.rebar->GetYieldStrength()); } },
      { .name = "rebar.fu", .element = ElementKind::Rebar, .kind = ValueKind::Stress, .description = "reinforcing bar ultimate strength", .display_unit = DU::Stress,
        .get = [](const ExportContext& c) { return ExportValue(c.rebar->GetUltimateStrength()); } },
      { .name = "rebar.elongation", .element = ElementKind::Rebar, .kind = ValueKind::Ratio, .description = "reinforcing bar elongation at fracture",
        .get = [](const ExportContext& c) { return ExportValue(c.rebar->GetElongation()); } },
      { .name = "rebar.grade", .element = ElementKind::Rebar, .kind = ValueKind::Text, .description = "reinforcing bar material (e.g. AASHTO M31 (A615) - Grade 60)",
        .get = [](const ExportContext& c) { USES_CONVERSION; return ExportValue(std::string(T2A(WBFL::LRFD::RebarPool::GetMaterialName(c.rebar->GetType(), c.rebar->GetGrade()).c_str()))); } },
      { .name = "rebar.specification", .element = ElementKind::Rebar, .kind = ValueKind::Text, .description = "reinforcing bar specification (e.g. ASTM A615 (AASHTO M31))",
        .get = [](const ExportContext& c) { return ExportValue(GetRebarSpecification(c.rebar)); } },
      { .name = "rebar.specification_edition", .element = ElementKind::Rebar, .kind = ValueKind::Text, .description = "edition of the reinforcing bar specification",
        .get = [](const ExportContext& c) { return ExportValue(GetRebarSpecificationEdition(c.rebar)); } },

      //
      // Reinforcing bars (the bar of a bar type, see BarShape.h)
      //
      { .name = "rebar.bar_mark", .element = ElementKind::Rebar, .kind = ValueKind::Text, .description = "bar mark (e.g. G2)",
        .get = [](const ExportContext& c) { return ExportValue(c.bar->mark); } },
      { .name = "rebar.bar_size", .element = ElementKind::Rebar, .kind = ValueKind::Text, .description = "bar size (e.g. #5)",
        .get = [](const ExportContext& c) { USES_CONVERSION; return ExportValue(std::string(T2A(WBFL::LRFD::RebarPool::GetBarSize(c.bar->rebar->GetSize()).c_str()))); } },
      { .name = "rebar.bar_mass", .element = ElementKind::Rebar, .kind = ValueKind::Mass, .description = "total mass of a bar, from its centerline length and nominal diameter", .display_unit = DU::Mass,
        .get = [](const ExportContext& c) { return ExportValue(c.bar->GetMass()); } },
      { .name = "rebar.bar_element", .element = ElementKind::Rebar, .kind = ValueKind::Text, .description = "element the bar reinforces (e.g. BEAM)",
        .get = [](const ExportContext& c) { return c.bar->element.empty() ? ExportValue::NoValue() : ExportValue(c.bar->element); } },
      { .name = "rebar.bar_use", .element = ElementKind::Rebar, .kind = ValueKind::Text, .description = "use of the bar (e.g. STIRRUP)",
        .get = [](const ExportContext& c) { return c.bar->use.empty() ? ExportValue::NoValue() : ExportValue(c.bar->use); } },
      { .name = "rebar.bar_position", .element = ElementKind::Rebar, .kind = ValueKind::Text, .description = "position of the bar in the element (e.g. TOP)",
        .get = [](const ExportContext& c) { return c.bar->position.empty() ? ExportValue::NoValue() : ExportValue(c.bar->position); } },
      { .name = "rebar.cover_top", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "cover to the top face", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { return bar_cover(c.bar->cover_top); } },
      { .name = "rebar.cover_side", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "cover to the side faces", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { return bar_cover(c.bar->cover_side); } },
      { .name = "rebar.cover_bottom", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "cover to the bottom face", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { return bar_cover(c.bar->cover_bottom); } },
      { .name = "rebar.cover_end", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "cover to the end faces", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { return bar_cover(c.bar->cover_end); } },

      //
      // The bar's bend shape. PGSuper's shape codes and dimensions are those of ACI 315-99 (BarDefinition in BarShape.h).
      // Absent for a bar without a shape code
      //
      { .name = "rebar.shape_standard", .element = ElementKind::Rebar, .kind = ValueKind::Text, .description = "detailing standard of the bar's bend shape code (ACI 315-99)",
        .get = [](const ExportContext& c) { return bend_shape_value(c, std::string("ACI 315-99")); } },
      { .name = "rebar.shape_standard_version", .element = ElementKind::Rebar, .kind = ValueKind::Text, .description = "version of the detailing standard (1999)",
        .get = [](const ExportContext& c) { return bend_shape_value(c, std::string("1999")); } },
      { .name = "rebar.bend_shape", .element = ElementKind::Rebar, .kind = ValueKind::Text, .description = "the bar's bend shape code (e.g. STRAIGHT, 17, S11)",
        .get = [](const ExportContext& c) { return bend_shape_value(c, c.bar ? c.bar->shape_code : std::string()); } },
      { .name = "rebar.bend_radius", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "inside radius of the bar's bends", .display_unit = DU::ComponentDim,
        .get = [](const ExportContext& c) { return bend_shape_value(c, c.bar ? c.bar->bend_radius : 0.0); } },
      { .name = "rebar.dimension_a", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "dimension A of the bar's bend shape", .display_unit = DU::ComponentDim,
        .get = [](const ExportContext& c) { return bar_dimension(c, "DimensionA"); } },
      { .name = "rebar.dimension_b", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "dimension B of the bar's bend shape", .display_unit = DU::ComponentDim,
        .get = [](const ExportContext& c) { return bar_dimension(c, "DimensionB"); } },
      { .name = "rebar.dimension_c", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "dimension C of the bar's bend shape", .display_unit = DU::ComponentDim,
        .get = [](const ExportContext& c) { return bar_dimension(c, "DimensionC"); } },
      { .name = "rebar.dimension_d", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "dimension D of the bar's bend shape", .display_unit = DU::ComponentDim,
        .get = [](const ExportContext& c) { return bar_dimension(c, "DimensionD"); } },
      { .name = "rebar.dimension_e", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "dimension E of the bar's bend shape", .display_unit = DU::ComponentDim,
        .get = [](const ExportContext& c) { return bar_dimension(c, "DimensionE"); } },
      { .name = "rebar.dimension_f", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "dimension F of the bar's bend shape", .display_unit = DU::ComponentDim,
        .get = [](const ExportContext& c) { return bar_dimension(c, "DimensionF"); } },
      { .name = "rebar.dimension_g", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "dimension G of the bar's bend shape", .display_unit = DU::ComponentDim,
        .get = [](const ExportContext& c) { return bar_dimension(c, "DimensionG"); } },
      { .name = "rebar.dimension_h", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "dimension H of the bar's bend shape", .display_unit = DU::ComponentDim,
        .get = [](const ExportContext& c) { return bar_dimension(c, "DimensionH"); } },
      { .name = "rebar.dimension_j", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "dimension J of the bar's bend shape", .display_unit = DU::ComponentDim,
        .get = [](const ExportContext& c) { return bar_dimension(c, "DimensionJ"); } },
      { .name = "rebar.dimension_k", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "dimension K of the bar's bend shape", .display_unit = DU::ComponentDim,
        .get = [](const ExportContext& c) { return bar_dimension(c, "DimensionK"); } },
      { .name = "rebar.dimension_r", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "dimension R of the bar's bend shape", .display_unit = DU::ComponentDim,
        .get = [](const ExportContext& c) { return bar_dimension(c, "DimensionR"); } },
      { .name = "rebar.dimension_o", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "dimension O of the bar's bend shape", .display_unit = DU::ComponentDim,
        .get = [](const ExportContext& c) { return bar_dimension(c, "DimensionO"); } },
      { .name = "rebar.dimension_v", .element = ElementKind::Rebar, .kind = ValueKind::Length, .description = "dimension V of the bar's bend shape", .display_unit = DU::ComponentDim,
        .get = [](const ExportContext& c) { return bar_dimension(c, "DimensionV"); } },

      //
      // Bearings
      //
      { .name = "bearing.fixed_x", .element = ElementKind::Bearing, .kind = ValueKind::Boolean, .description = "bearing fixed along the girder",
        .get = [](const ExportContext& c) { return ExportValue(TargetValue(c.bearing->FixedX)); } },
      { .name = "bearing.fixed_y", .element = ElementKind::Bearing, .kind = ValueKind::Boolean, .description = "bearing fixed across the girder",
        .get = [](const ExportContext& c) { return ExportValue(TargetValue(c.bearing->FixedY)); } },
      { .name = "bearing.displacement_accommodated", .element = ElementKind::Bearing, .kind = ValueKind::Boolean, .description = "list of the displacements accommodated along, across, and normal to the girder",
        .get = [](const ExportContext& c) { return ExportValue::List({ !c.bearing->FixedX, !c.bearing->FixedY, false }); } },
      { .name = "bearing.rotation_accommodated", .element = ElementKind::Bearing, .kind = ValueKind::Boolean, .description = "list of the rotations accommodated about the axes along, across, and normal to the girder (all of them for an elastomeric bearing)",
        .get = [](const ExportContext& c) { return ExportValue::List({ true, true, true }); } },
      { .name = "bearing.height", .element = ElementKind::Bearing, .kind = ValueKind::Length, .description = "bearing height", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { return ExportValue(c.bearing->Height); } },
      { .name = "bearing.length", .element = ElementKind::Bearing, .kind = ValueKind::Length, .description = "length of a rectangular bearing, along the girder", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { return c.bearing->Shape == bsRound ? ExportValue::Absent() : ExportValue(c.bearing->Length); } },
      { .name = "bearing.width", .element = ElementKind::Bearing, .kind = ValueKind::Length, .description = "width of a rectangular bearing, across the girder", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { return c.bearing->Shape == bsRound ? ExportValue::Absent() : ExportValue(c.bearing->Width); } },
      { .name = "bearing.diameter", .element = ElementKind::Bearing, .kind = ValueKind::Length, .description = "diameter of a round bearing", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { return c.bearing->Shape == bsRound ? ExportValue(c.bearing->Length) : ExportValue::Absent(); } },
      { .name = "bearing.plate_count", .element = ElementKind::Bearing, .kind = ValueKind::Count, .description = "number of steel shims (one more than the internal elastomer layers)",
        .get = [](const ExportContext& c) { return ExportValue((Int64)c.bearing->NumIntLayers + 1); } },
      { .name = "bearing.plate_thickness", .element = ElementKind::Bearing, .kind = ValueKind::Length, .description = "list of the steel shim thicknesses", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { return ExportValue::List(std::vector<TargetValue>(c.bearing->NumIntLayers + 1, c.bearing->ShimThickness)); } },
      { .name = "bearing.cover_thickness", .element = ElementKind::Bearing, .kind = ValueKind::Length, .description = "thickness of the external elastomer layers", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { return ExportValue(c.bearing->CoverThickness); } },
      { .name = "bearing.layer_thickness", .element = ElementKind::Bearing, .kind = ValueKind::Length, .description = "thickness of the internal elastomer layers", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { return ExportValue(c.bearing->ElastomerThickness); } },
      { .name = "bearing.top_elevation", .element = ElementKind::Bearing, .kind = ValueKind::Length, .description = "elevation of the top of the bearing", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c) { return ExportValue(c.bearing_elevation->TopBrgElevation); } },
      { .name = "bearing.bottom_elevation", .element = ElementKind::Bearing, .kind = ValueKind::Length, .description = "elevation of the bottom of the bearing (bearing seat)", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c) { return ExportValue(c.bearing_elevation->BrgSeatElevation); } },
      { .name = "bearing.girder_slope", .element = ElementKind::Bearing, .kind = ValueKind::Ratio, .description = "longitudinal slope of the girder at the bearing",
        .get = [](const ExportContext& c) { return ExportValue(c.bearing_elevation->GirderGrade); } },
      { .name = "bearing.girder_slope_magnitude", .element = ElementKind::Bearing, .kind = ValueKind::Ratio, .description = "longitudinal slope of the girder at the bearing, without its sign (for a 0 to 1 ratio, e.g. IfcNormalisedRatioMeasure)",
        .get = [](const ExportContext& c) { return ExportValue(fabs(c.bearing_elevation->GirderGrade)); } },
      { .name = "bearing.support_condition", .element = ElementKind::Bearing, .kind = ValueKind::Text, .description = "support condition of the pier (its boundary condition): Fixed (hinge) or Expansion (roller)",
        .get = [](const ExportContext& c) { return ExportValue(support_condition(c, false)); } },

      //
      // Pier diaphragms and intermediate diaphragms (PGSuper uses the deck concrete for them)
      //
      { .name = "diaphragm.type", .element = ElementKind::Diaphragm, .kind = ValueKind::Text, .description = "diaphragm type: End (a pier diaphragm) or Intermediate",
        .get = [](const ExportContext& c) { return ExportValue(std::string(c.intermediate_diaphragm ? "Intermediate" : "End")); } },
      { .name = "diaphragm.support_condition", .element = ElementKind::Diaphragm, .kind = ValueKind::Text, .description = "support condition of the pier (its boundary condition): Fixed (hinge), Expansion (roller), or Continuous (continuous or integral). Pier diaphragms only",
        .get = [](const ExportContext& c) { return c.intermediate_diaphragm ? ExportValue::Absent() : ExportValue(support_condition(c, true)); } },
      { .name = "diaphragm.length", .element = ElementKind::Diaphragm, .kind = ValueKind::Length, .description = "length of an intermediate diaphragm, from web face to web face", .display_unit = DU::SpanLength,
        .get = [](const ExportContext& c) { return c.intermediate_diaphragm ? ExportValue(c.intermediate_diaphragm->length) : ExportValue::Absent(); } },
      { .name = "diaphragm.cross_section_area", .element = ElementKind::Diaphragm, .kind = ValueKind::Area, .description = "cross section area of an intermediate diaphragm (height times thickness)", .display_unit = DU::SmallArea,
        .get = [](const ExportContext& c)
         {
            const auto* d = c.intermediate_diaphragm;
            return d && d->bGeometry ? ExportValue(d->height * d->thickness) : ExportValue::Absent();
         } },
      { .name = "diaphragm.net_volume", .element = ElementKind::Diaphragm, .kind = ValueKind::Volume, .description = "volume of an intermediate diaphragm, whose ends follow the girders (absent when the rule gives only the weight)", .display_unit = DU::Volume,
        .get = [](const ExportContext& c)
         {
            const auto* d = c.intermediate_diaphragm;
            return d && d->bGeometry ? ExportValue(d->volume) : ExportValue::Absent();
         } },
      { .name = "diaphragm.net_weight", .element = ElementKind::Diaphragm, .kind = ValueKind::Mass, .description = "mass of an intermediate diaphragm, as PGSuper's diaphragm load has it (weight and mass are the same in IfcQuantityWeight)", .display_unit = DU::Mass,
        .get = [](const ExportContext& c) { return c.intermediate_diaphragm ? ExportValue(c.intermediate_diaphragm->mass) : ExportValue::Absent(); } },
      { .name = "diaphragm.fc", .element = ElementKind::Diaphragm, .kind = ValueKind::Stress, .description = "diaphragm concrete strength, f'c", .display_unit = DU::Stress,
        .get = [](const ExportContext& c) { return ExportValue(deck_fc(c)); } },
      { .name = "diaphragm.strength_class", .element = ElementKind::Diaphragm, .kind = ValueKind::Text, .description = "diaphragm concrete strength class",
        .get = [](const ExportContext& c) { return ExportValue(strength_class(c.broker, deck_fc(c))); } },
      { .name = "diaphragm.max_aggregate_size", .element = ElementKind::Diaphragm, .kind = ValueKind::Length, .description = "diaphragm concrete maximum aggregate size", .display_unit = DU::Deflection,
        .get = [](const ExportContext& c) { return ExportValue(deck_max_aggregate_size(c)); } },
   };
   return targets;
}

const TargetDef* FindTargetDef(std::string_view name)
{
   const auto& targets = GetTargetDefs();
   auto found = std::find_if(targets.begin(), targets.end(), [name](const auto& target) {return target.name == name; });
   if (found != targets.end())
      return &(*found);

   // a target of the export extension whose export is in progress
   const auto* pExtension = GetActiveExtensionContent();
   return pExtension ? pExtension->FindTarget(name) : nullptr;
}

namespace
{
   const std::vector<std::pair<ElementKind, std::string_view>>& element_role_names()
   {
      static const std::vector<std::pair<ElementKind, std::string_view>> names{
         { ElementKind::Project, "project" },
         { ElementKind::Site, "site" },
         { ElementKind::Bridge, "bridge" },
         { ElementKind::Superstructure, "superstructure" },
         { ElementKind::Substructure, "substructure" },
         { ElementKind::DeckPart, "deck_part" },
         { ElementKind::Pier, "pier" },
         { ElementKind::Abutment, "abutment" },
         { ElementKind::Foundation, "foundation" },
         { ElementKind::ErectionTower, "erection_tower" },
         { ElementKind::Alignment, "alignment" },
         { ElementKind::Referent, "referent" },
         { ElementKind::Girder, "girder" },
         { ElementKind::GirderAssembly, "girder_assembly" },
         { ElementKind::ClosureJoint, "closure_joint" },
         { ElementKind::Tendon, "tendon" },
         { ElementKind::TendonBundle, "tendon_bundle" },
         { ElementKind::Rebar, "rebar" },
         { ElementKind::ReinforcementCage, "reinforcement_cage" },
         { ElementKind::Deck, "deck" },
         { ElementKind::Haunch, "haunch" },
         { ElementKind::Bearing, "bearing" },
         { ElementKind::Diaphragm, "diaphragm" },
         { ElementKind::Barrier, "barrier" },
      };
      return names;
   }
}

std::string_view GetElementRoleName(ElementKind kind)
{
   for (const auto& [k, name] : element_role_names())
   {
      if (k == kind)
         return name;
   }

   // an element role of the export extension whose export is in progress
   if (const auto* pExtension = GetActiveExtensionContent())
   {
      if (const auto* role = pExtension->FindRole(kind))
         return role->name;
   }

   ASSERT(false); // every kind should have a name
   return "";
}

bool GetElementKind(std::string_view role_name, ElementKind& kind)
{
   for (const auto& [k, name] : element_role_names())
   {
      if (name == role_name)
      {
         kind = k;
         return true;
      }
   }

   if (const auto* pExtension = GetActiveExtensionContent())
   {
      if (const auto* role = pExtension->FindRole(role_name))
      {
         kind = role->kind;
         return true;
      }
   }
   return false;
}

ElementKind GetTargetElement(ElementKind role)
{
   return role == ElementKind::Abutment ? ElementKind::Pier : role;
}

bool HasUnit(ValueKind kind)
{
   return kind == ValueKind::Stress || kind == ValueKind::Length || kind == ValueKind::Angle || kind == ValueKind::Force || kind == ValueKind::Area || kind == ValueKind::Mass ||
      kind == ValueKind::Time || kind == ValueKind::LinearForce || kind == ValueKind::MassDensity || kind == ValueKind::Moment || kind == ValueKind::Volume;
}

bool IsNumeric(ValueKind kind)
{
   return HasUnit(kind) || kind == ValueKind::Ratio || kind == ValueKind::Count || kind == ValueKind::Real;
}

std::string_view GetValueKindName(ValueKind kind)
{
   switch (kind)
   {
   case ValueKind::Stress: return "stress";
   case ValueKind::Length: return "length";
   case ValueKind::Angle: return "angle";
   case ValueKind::Force: return "force";
   case ValueKind::Area: return "area";
   case ValueKind::Mass: return "mass";
   case ValueKind::Volume: return "volume";
   case ValueKind::Ratio: return "ratio";
   case ValueKind::Count: return "count";
   case ValueKind::Boolean: return "boolean";
   case ValueKind::Text: return "text";
   case ValueKind::TextList: return "text list";
   case ValueKind::Time: return "time";
   case ValueKind::LinearForce: return "linear force";
   case ValueKind::MassDensity: return "mass density";
   case ValueKind::Real: return "number";
   case ValueKind::Moment: return "moment";
   }
   ASSERT(false);
   return "";
}

std::string FormatTargetValue(const TargetValue& value)
{
   std::ostringstream os;
   std::visit([&os](const auto& v)
      {
         using T = std::decay_t<decltype(v)>;
         if constexpr (std::is_same_v<T, bool>)
            os << (v ? "true" : "false");
         else if constexpr (std::is_same_v<T, std::string>)
            os << "\"" << v << "\"";
         else
            os << v;
      }, value);
   return os.str();
}
