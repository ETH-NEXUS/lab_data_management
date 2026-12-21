/**
 * Tests for creating a new material from the add-item window:
 * what is required, and the request that is sent to the API.
 */

import { describe, expect, it } from 'vitest'

import {
  buildNewMaterialPayload,
  getNewMaterialValidationMessages,
  isReagentItemTypeName,
  type NewMaterialDraft,
} from '~/components/inventory/add-item/inventoryNewMaterial.utils'

const completeDraft: NewMaterialDraft = {
  name: ' Filter tips 200ul ',
  unitId: '5',
  storageTemperature: '',
}

describe('isReagentItemTypeName', () => {
  it('recognises reagents regardless of case and spaces', () => {
    expect(isReagentItemTypeName('Reagent')).toBe(true)
    expect(isReagentItemTypeName(' reagents ')).toBe(true)
  })

  it('does not treat other item types as reagents', () => {
    expect(isReagentItemTypeName('tip box')).toBe(false)
    expect(isReagentItemTypeName('')).toBe(false)
  })
})

describe('getNewMaterialValidationMessages', () => {
  it('returns nothing for a complete draft', () => {
    expect(getNewMaterialValidationMessages(completeDraft, false)).toEqual([])
  })

  it('asks for name and unit when both are missing', () => {
    const messages = getNewMaterialValidationMessages({ name: '  ', unitId: '', storageTemperature: '' }, false)

    expect(messages).toEqual(['Name is required.', 'Unit is required.'])
  })

  it('asks for a storage temperature only for reagents', () => {
    expect(getNewMaterialValidationMessages(completeDraft, true)).toEqual([
      'Storage temperature is required for reagents.',
    ])
  })
})

describe('buildNewMaterialPayload', () => {
  it('builds the request with trimmed name, item type and first unit', () => {
    expect(buildNewMaterialPayload(completeDraft, 3, false)).toEqual({
      product_name: 'Filter tips 200ul',
      item_type_id: 3,
      initial_unit_id: 5,
    })
  })

  it('adds the storage temperature for a reagent', () => {
    const reagentDraft = { ...completeDraft, name: 'Ethanol', storageTemperature: 'RT' }

    expect(buildNewMaterialPayload(reagentDraft, 9, true)).toEqual({
      product_name: 'Ethanol',
      item_type_id: 9,
      initial_unit_id: 5,
      storage_temperature: 'RT',
    })
  })

  it('leaves out a storage temperature for other item types', () => {
    const draftWithTemperature = { ...completeDraft, storageTemperature: 'RT' }

    expect(buildNewMaterialPayload(draftWithTemperature, 3, false)).not.toHaveProperty('storage_temperature')
  })

  it('returns null when something required is missing', () => {
    expect(buildNewMaterialPayload({ ...completeDraft, unitId: '' }, 3, false)).toBeNull()
    expect(buildNewMaterialPayload(completeDraft, 0, false)).toBeNull()
    expect(buildNewMaterialPayload(completeDraft, 9, true)).toBeNull()
  })
})
